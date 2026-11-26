"""Local HTML front end for Open Babel and AutoDock Vina 1.2."""
import csv
import json
import math
import os
import random
import re
import shutil
import subprocess
import tempfile
import threading
import uuid
import zipfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlsplit

APP = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("DOCKBATCH_JOBS", APP / "jobs")).resolve()
SLOTS = threading.BoundedSemaphore(1)
TOKEN = re.compile(r"(?:(?P<chain>[A-Za-z0-9_]):)?(?P<name>[A-Za-z]{3})(?P<num>-?\d+)(?P<icode>[A-Za-z]?)")


def box(receptor, selection):
    atoms = {}
    for line in receptor.splitlines():
        if line[:6].strip() in ("ATOM", "HETATM"):
            key = (line[21:22].strip(), line[17:20].strip().upper(),
                   int(line[22:26]), line[26:27].strip().upper())
            xyz = tuple(float(line[i:i+8]) for i in (30, 38, 46))
            if not all(map(math.isfinite, xyz)):
                raise ValueError("Invalid receptor coordinates.")
            atoms.setdefault(key, []).append(xyz)
    points, selected = [], []
    for word in re.split(r"[\s,]+", selection.strip(" ,\r\n\t")):
        m = TOKEN.fullmatch(word)
        if not m:
            raise ValueError(f"Invalid residue '{word}'. Use PHE1 or A:PHE1.")
        chain, name, num, code = m.groups()
        hits = [k for k in atoms if k[1:] == (name.upper(), int(num), code.upper())
                and (chain is None or k[0] == chain.replace("_", ""))]
        if len(hits) != 1:
            why = "missing in receptor" if not hits else "ambiguous across chains"
            raise ValueError(f"{word} is {why}. Check numbering or specify the chain.")
        points.extend(atoms[hits[0]])
        selected.append(hits[0])
    config = {}
    for axis, coords in zip("xyz", zip(*points)):
        lo, hi = min(coords), max(coords)
        config["center_" + axis] = round((lo + hi) / 2, 4)
        config["size_" + axis] = round(max(20, hi - lo + 10), 4)
    return config, selected


def expand_ligands(files):
    ligands = []
    for item in files:
        if item["name"].lower().endswith(".sdf"):
            text = item["text"].replace("\r\n", "\n").replace("\r", "\n")
            records = re.split(r"^\$\$\$\$[ \t]*(?:\n|$)", text, flags=re.MULTILINE)
            for index, record in enumerate([r for r in records if r.strip()] or [""], 1):
                title = record.partition("\n")[0].strip()
                ligands.append(dict(name=item["name"], text=record, record=index, title=title))
        else:
            ligands.append(item)
    return ligands


def prepare_mol2(ligand, work, prep, results, label):
    mol2 = work / "ligand.mol2"
    if "record" in ligand:
        record = ligand["text"]
        if not re.search(r"^M  END[ \t]*$", record, re.MULTILINE):
            raise ValueError("Incomplete SDF record (missing M  END).")
        (work / "ligand.sdf").write_text(record.rstrip() + "\n$$$$\n", encoding="utf8")
        args = ["obabel", "-isdf", "ligand.sdf", "-omol2", "-O", mol2.name]
        # The molfile header carries the dimensionality in columns 21–22.
        header = record.splitlines()[1:2]
        command(args, work, prep)
        dim = header[0][20:22].upper() if header else ""
        if dim != "3D" and mol2.is_file():
            converted = mol2.read_text()
            atoms = converted.partition("@<TRIPOS>ATOM")[2].partition("@<TRIPOS>")[0]
            z_values = [float(line.split()[4]) for line in atoms.splitlines() if line.strip()]
            if z_values and (dim == "2D" or max(z_values) - min(z_values) < 1e-6):
                mol2.unlink()
                command(args + ["--gen3d"], work, prep)
    else:
        mol2.write_text(ligand["text"], encoding="utf8")
    if not mol2.exists() or mol2.read_text().upper().count("@<TRIPOS>MOLECULE") != 1:
        raise ValueError("Expected one converted molecule. Check the preparation log.")
    if "record" in ligand:
        shutil.copyfile(mol2, results / (label + ".mol2"))


def command(args, directory, log):
    with log.open("a", encoding="utf8") as stream:
        stream.write(json.dumps(args) + "\n")
        stream.flush()
        result = subprocess.run(args, cwd=directory, stdout=stream, stderr=subprocess.STDOUT, env={**os.environ, "OMP_NUM_THREADS": "1"}, timeout=300 if "--gen3d" in args else None)
    if result.returncode:
        raise ValueError(f"{args[0]} exited with code {result.returncode}. See {log.name}.")


def status(folder, **values):
    temp = folder / "state.tmp"
    temp.write_text(json.dumps(values))
    temp.replace(folder / "state.json")


def run(folder, data, config, selected):
    try:
        batch(folder, data, config, selected)
    except Exception as exc:
        status(folder, state="failed", message=str(exc))
    finally:
        SLOTS.release()


def batch(folder, data, config, selected):
    log, results = folder / "log", folder / "results"
    log.mkdir()
    results.mkdir()
    receptor = results / "receptor.pdbqt"
    receptor.write_text(data["receptor"], encoding="utf8")
    (log / "box.txt").write_text("".join(f"{k} = {v}\n" for k,v in config.items()))
    versions = [subprocess.check_output(cmd, text=True).strip()
                for cmd in (["vina", "--version"], ["obabel", "-V"])]
    (log / "settings.json").write_text(json.dumps(dict(versions=versions, residues=selected,
        target=data["target"], grid=config, exhaustiveness=8, num_modes=9, cpu=1,
        padding_per_face_A=5, minimum_axis_A=20), indent=2))
    total = 3 * len(data["ligands"])
    seeds = iter(random.SystemRandom().sample(range(1, 2147483647), total))
    done = failures = 0
    rows = []
    with (log / "scores.csv").open("w", newline="", encoding="utf8") as sheet:
        writer = csv.writer(sheet)
        writer.writerow(["ligand", "file_id", "run", "seed", "status", "best_kcal_mol", "detail"])
        for i, ligand in enumerate(data["ligands"], 1):
            name = ligand["name"]
            label = f"{i:04d}_" + re.sub(r"[^a-zA-Z0-9_-]", "_", Path(name).stem)[:64]
            if "record" in ligand:
                name += f" [record {ligand['record']}: {ligand['title'] or 'untitled'}]"
            safe_name = "'" + name if name.startswith(("=", "+", "-", "@", "\t","\r")) else name
            with tempfile.TemporaryDirectory(dir=folder) as tmp:
                work = Path(tmp)
                prep = log / (label + "_preparation.txt")
                error = ""
                try:
                    prepare_mol2(ligand, work, prep, results, label)
                    command(["obabel", "-imol2", "ligand.mol2", "-opdbqt", "-O", "ligand.pdbqt",
                             "-h", "--partialcharge", "gasteiger"], work, prep)
                    prepared = (work / "ligand.pdbqt").read_text()
                    if "ROOT" not in prepared or "TORSDOF" not in prepared or not any(
                            l.startswith(("ATOM  ", "HETATM")) for l in prepared.splitlines()):
                        raise ValueError("Open Babel did not produce a flexible ligand PDBQT.")
                except (ValueError, OSError, subprocess.TimeoutExpired) as exc:
                    error = str(exc)
                    with prep.open("a") as f:
                        print(error, file=f)
                for run_id in range(1, 4):
                    seed = next(seeds)
                    stem = f"{label}_run{run_id}"
                    runlog = log / (stem + ".txt")
                    out = work / (stem + "_out.pdbqt")
                    scores = []
                    message, score = error, ""
                    status(folder, state="running", message=f"{name} · run {run_id} of 3", done=done, total=total)
                    if not error:
                        try:
                            command(["vina", "--receptor", str(receptor), "--ligand", "ligand.pdbqt",
                                     "--config", str(log / "box.txt"), "--seed", str(seed),
                                     "--cpu", "1", "--exhaustiveness", "8", "--num_modes", "9",
                                     "--out", out.name], work, runlog)
                            scores = [float(l.split()[3]) for l in out.read_text().splitlines()
                                      if l.startswith("REMARK VINA RESULT:")]
                            if not scores or not all(map(math.isfinite, scores)):
                                raise ValueError("Vina returned no valid scored poses.")
                            out.replace(results / out.name)
                            score = min(scores)
                        except (OSError, ValueError) as exc:
                            message = str(exc)
                    if message:
                        with runlog.open("a") as f:
                            print(message, file=f)
                        failures += 1
                    writer.writerow([safe_name, label, run_id, seed, "failed" if message else "ok", score, message])
                    rows.append(dict(ligand=name, file_id=label, run=run_id, seed=seed,
                                     scores=[] if message else scores, error=message))
                    done += 1
                    sheet.flush()
    with (log / "affinities.csv").open("w", newline="", encoding="utf8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["ligand", "file_id", "run", "seed", "pose", "affinity_kcal_mol", "status"])
        for row in rows:
            name = row["ligand"]
            if name.startswith(("=", "+", "-", "@", "\t", "\r")):
                name = "'" + name
            prefix = [name, row["file_id"], row["run"], row["seed"]]
            if row["error"]:
                writer.writerow(prefix + ["", "", "failed"])
            for pose, affinity in enumerate(row["scores"], 1):
                writer.writerow(prefix + [pose, affinity, "ok"])
    (folder / "affinities.json").write_text(json.dumps(rows))
    with zipfile.ZipFile(folder / "batch.zip", "w", zipfile.ZIP_DEFLATED) as archive:
        for directory in (log, results):
            for item in sorted(directory.iterdir()):
                archive.write(item, item.relative_to(folder))
    status(folder, state="finished", message=f"{done-failures} of {total} runs produced scored poses.",
           done=done, total=total, failures=failures)


class Handler(BaseHTTPRequestHandler):
    def reply(self, code, value):
        body = json.dumps(value).encode()
        self.send_response(code)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        path = urlsplit(self.path).path
        if path == "/":
            file, mime = APP / "index.html", "text/html; charset=utf-8"
        else:
            m = re.fullmatch(r"/jobs/([0-9a-f]{32})/(state\.json|batch\.zip|affinities\.json)", path)
            if not m:
                return self.send_error(404)
            file = ROOT / m[1] / m[2]
            mime = "application/zip" if file.suffix == ".zip" else "application/json"
        if not file.is_file():
            return self.send_error(404)
        with file.open("rb") as stream:
            self.send_response(200)
            self.send_header("Content-Type", mime)
            self.send_header("Cache-Control", "no-store")
            if mime == "application/zip":
                self.send_header("Content-Disposition", 'attachment; filename="docking_batch.zip"')
            self.end_headers()
            shutil.copyfileobj(stream, self.wfile)

    def do_POST(self):
        if self.path != "/jobs":
            return self.send_error(404)
        if self.headers.get_content_type() != "application/json":
            return self.reply(415, {"error":"Expected JSON."})
        try:
            length = int(self.headers.get("Content-Length", 0))
            if not 0 < length <= 128 * 1024**2:
                return self.reply(413, {"error":"Split this batch into smaller uploads (128 MiB limit)."})
            data = json.loads(self.rfile.read(length))
            ligands = data["ligands"]
            if not data["target"].lower().endswith(".pdbqt") or not ligands or any(
                not x["name"].lower().endswith((".mol2", ".sdf")) or not isinstance(x["text"], str) for x in ligands):
                raise ValueError("Select one PDBQT receptor and at least one MOL2 or SDF ligand.")
            data["ligands"] = ligands = expand_ligands(ligands)
            config, selected = box(data["receptor"], data["residues"])
        except (KeyError, TypeError, AttributeError, ValueError) as exc:
            return self.reply(400, {"error":str(exc)})
        for tool in ("vina", "obabel"):
            if not shutil.which(tool):
                return self.reply(503, {"error":f"Install {tool} in the codespace using the README setup command."})
        if not SLOTS.acquire(blocking=False):
            return self.reply(409, {"error":"A batch is running. Wait for it to finish."})
        try:
            job = uuid.uuid4().hex
            folder = ROOT / job
            folder.mkdir(parents=True)
            status(folder, state="running", message="Preparing ligands", done=0, total=3*len(ligands))
            threading.Thread(target=run, args=(folder,data,config,selected)).start()
        except Exception:
            SLOTS.release()
            raise
        self.reply(202, {"job":job, "box":config})


if __name__ == "__main__":
    print("Open http://localhost:8765", flush=True)
    ThreadingHTTPServer((os.environ.get("DOCKBATCH_BIND","127.0.0.1"), 8765), Handler).serve_forever()
