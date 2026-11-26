# DockBatch

A browser interface for single-receptor batch docking with AutoDock Vina 1.2. Each prepared ligand is docked three times, in three separate Vina processes.

## Run in GitHub Codespaces

1. Extract DockBatch.zip and commit its **contents** at the root of your GitHub repository. The root should contain app.py, index.html and .devcontainer/devcontainer.json. The dot-prefixed directory may be hidden in your file manager.
2. Open the repository on GitHub. Select **Code → Codespaces → Create codespace**. Wait for the setup command to finish installing Python, Vina and Open Babel in the codespace.
3. In the codespace terminal, run `python3 app.py` and leave the process running.
4. Open the **Ports** tab and choose **Open in Browser** for port **8765**. If it is missing, use **Forward a Port** and enter 8765.

If uploading files through GitHub's web interface, you can also create .devcontainer/devcontainer.json using **Add file → Create new file**. For an existing Debian or Ubuntu codespace that did not pick up the configuration, run `sudo apt-get update && sudo apt-get install -y python3 autodock-vina openbabel` once, then run `python3 app.py` from the folder containing the app. No local installation is required.

## Submit a batch

Select a prepared rigid receptor PDBQT and one or more SDF or MOL2 files. Multi-record SDF libraries are split into molecules in input order. Each record gets an ID and three independent runs. A MOL2 file should contain one 3D small molecule. Use the intended protonation state and correct bond types.

Open Babel converts each SDF record to MOL2. For 2D input, it generates a 3D conformer; tagged 3D input keeps its supplied geometry. For untagged input the app uses the spread of z coordinates to identify flat structures. Converted MOL2 files are included in results/. Open Babel adds missing hydrogens and assigns Gasteiger charges during flexible PDBQT conversion. Preparation choices can affect docking. An identical input PDBQT, search box, Vina version, settings and seed are needed to compare a run to a manual Vina run.

Enter residues using the numbering in the receptor file. Commas, spaces and new lines are supported. A:PHE1 selects chain A, _:PHE1 selects a blank chain, and A:ASP47B includes insertion code B. Chain identifiers are case sensitive. Missing or ambiguous residues stop submission.

Click **Start docking**. For each axis the search center is halfway between the smallest and largest coordinates across all atoms of the chosen residues. Each side length is the atom span plus 10 Å (5 Å padding on each face), enlarged to 20 Å where necessary. This is a geometric default. Check the displayed center and dimensions for your target and ligand sizes. Vina uses its default scoring function, exhaustiveness 8, up to 9 modes, and one CPU per run. Independent runs can produce similar poses or equal scores.

## Get the results

After completion, the browser shows one row per ligand and run, including its best score and each returned pose affinity. Click **Download batch ZIP**. The same files are also in jobs/<batch ID>/ on the backend computer.

| Folder | Contents |
| --- | --- |
| log/ | affinities.csv with one row per returned pose, plus scores.csv with the best affinity (kcal/mol) for each replicate, its seed and status. Each run's text log contains Vina output and its table of returned modes. The box, software versions, settings and ligand preparation logs are included. |
| results/ | The uploaded receptor.pdbqt and a separate native Vina …_run1_out.pdbqt, …_run2_out.pdbqt and …_run3_out.pdbqt for each successfully docked ligand. Numeric filename prefixes preserve duplicate ligand names. |

To view binding in PyMOL, open results/receptor.pdbqt and then the desired run's out.pdbqt in the same session. The receptor and ligand poses share coordinates. State 1 of the ligand object is the top-ranked pose. The untouched Vina output contains the ligand poses. The receptor file is shared by all runs.

A failed preparation or search is recorded in affinities.csv with one row per returned pose, plus scores.csv with an empty affinity. Other ligands continue. A batch processes sequentially. Keep the codespace running until docking completes. Closing the browser lets docking continue while the backend is running. Reopen the same page including its batch ID after the # to check progress. If the server stops mid-batch, completed files are retained in jobs/ and the batch must be submitted again. The upload limit is 128 MiB of JSON per batch.

Official Vina tutorial: https://autodock-vina.readthedocs.io/en/latest/docking_basic.html
