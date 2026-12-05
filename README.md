# BarcodeID — fungal ITS barcode identification

BarcodeID identifies fungi from an ITS (ITS1-5.8S-ITS2) sequence against a curated reference database. Each query goes
through k-mer retrieval, affine-gap semiglobal alignment and a Kimura 2-parameter distance, then a calibrated decision
cascade: **species → complex → species group → genus → unknown**. The tool reports at the finest level the evidence
supports and abstains rather than give a confident wrong species name.

This package runs locally: a Windows installer (or a zip that needs no installation), a command-line tool, a
Streamlit app on your own machine, or the same app in Docker.
BarcodeID needs no network: it opens no connection outside the computer it runs on, and sequences are analysed
there.

## Install BarcodeID on Windows

1. Download `BarcodeID-v1.0-Setup.exe` from the Releases page of this repository and run it. Windows may warn that the
   file was downloaded from the internet and is not signed ("Windows protected your PC"); choose "More info", then
   "Run anyway".
2. The installer needs no administrator rights: it installs BarcodeID for your account only, in an installation
   folder you choose at the first installation (by default `%LOCALAPPDATA%\Programs\BarcodeID`), then starts it.
   BarcodeID opens in its own window (Microsoft Edge without tabs or address bar, or Google Chrome in the same way
   when Edge cannot show it). Without either, it opens in the default web browser, and a small window titled
   BarcodeID shows its address; closing that small window stops BarcodeID.
3. Later, start BarcodeID from its icon in the Start menu or on the Desktop. To stop it, close its window.

To uninstall BarcodeID, use Settings > Apps > Installed apps > BarcodeID > Uninstall; it asks whether to delete your
results and reference databases too. These are kept in `%LOCALAPPDATA%\BarcodeID`, never in the installation
folder (by default `%LOCALAPPDATA%\Programs\BarcodeID`). A later installation goes to the same folder; to move
BarcodeID to another folder, uninstall it and install it again, answering "No" to keep your results and databases.

### Without installing

Download `BarcodeID-v1.0-windows-x64.zip` instead, unzip it into a folder with a short path such as Documents, and
double-click `BarcodeID.bat` in the unzipped folder `BarcodeID-v1.0-windows-x64`. The first start after unzipping
takes longer; later starts take a few seconds. To remove what BarcodeID keeps, delete `%LOCALAPPDATA%\BarcodeID`.

Both carry their own Python and install nothing else. BarcodeID needs no network and opens no connection outside the
computer itself; sequences are analysed on this computer. Its window is provided by Microsoft Edge, which connects to
Microsoft services on its own, as every time it runs, and keeps the name of the Windows account in the separate Edge
profile of BarcodeID; Google Chrome, when it shows the window, connects to Google services on its own in the same
way. BarcodeID does not control this. If you need help, send the file `barcodeid.log` from
`%LOCALAPPDATA%\BarcodeID\logs`; it records how BarcodeID started, never your sequences. Both are built from this
repository by `windows/build_windows_bundle.ps1` (installer script `windows/BarcodeID.iss`, launcher
`windows/BarcodeID.bat`).

## For advanced users

The sections below run BarcodeID from the source: with Python and pip (any system; `src/run_app.sh` on macOS and
Linux), with conda, in Docker, or on the command line.

### Install

Python 3.11, the version the lock is resolved for (the web interface needs Python 3.10 or later;
the command line alone runs on Python 3.9 or later). From the repository root:

```bash
python -m venv .venv
.venv/bin/pip install --require-hashes -r src/requirements.lock      # Windows: .venv\Scripts\pip ...
```

`src/requirements.lock` pins every package with its hash; `src/requirements.txt` holds what it was resolved from
(streamlit pinned to the release the interface is checked on, the other packages as version ranges). With conda:
`conda env create -f environment.yml` (same lock).

Docker (the image installs from the same lock, on a digest-pinned `python:3.11-slim`):

```bash
cd src
docker build -t barcodeid .
docker run --rm -p 127.0.0.1:8501:8501 barcodeid        # or: docker compose up
```

### Command line

Run from `src/` (the reference database is `src/data/ref.fasta` and its manifest):

```bash
cd src
python barcodeid_engine.py identify ../examples/smoke_queries.fasta --output-dir out --jsonl
python barcodeid_engine.py --version
```

Every run first verifies the SHA-256 chain of the database (`data/ref_manifest.json`) and stops if a file differs.

### App

```bash
cd src
streamlit run app.py          # or ./run_app.sh (Linux / macOS), run_app.bat (Windows)
```

Open http://localhost:8501. The app listens on 127.0.0.1 only. It identifies uploaded or pasted FASTA (up to 2,000
queries per run) and can build, export and import your own reference databases.

## Input

Nucleotide FASTA, one ITS sequence per record (ITS1-5.8S-ITS2; at most 1,800 bp per query). Either strand.

## Output

`<query>_result.csv` (UTF-8 with BOM), one row per query:

- `Primary_Level` / `Primary_ID`: the call — `species`, `complex`, `species_group` (species that ITS cannot
  separate here), `genus`, or `unknown`;
- `Primary_Confidence_Heuristic_Pct`, `Calibrated_Prob_Correct_Pct` (the confidence score of the call), `Primary_Reason`;
- per-level evidence (`Species_*`, `Complex_*`, `Genus_*`), the nearest reference (`Nearest_*`), `RunnerUp_Species`,
  `Margin`, `Ambiguous_Candidates`, `Top_Candidates`, `Group_Members`;
- `Complex_Note` (the public note for the reported taxon, e.g. a second marker to confirm it), `Recommendations`,
  `Display_Name` (current name with the clinically familiar name where they differ).

`--jsonl` also writes `<query>_result.jsonl` (one JSON object per query); each run writes `<query>_run.log` and
`<query>_stats.json`.

## Example

`examples/smoke_queries.fasta` holds 16 queries (yeasts, moulds, dermatophytes, a species group, a complex);
`examples/expected/` holds the CSV and JSONL this version gives for them:

```bash
cd src
python barcodeid_engine.py identify ../examples/smoke_queries.fasta --output-dir ../out --jsonl
```

## Reference database

`src/data/ref.fasta`: 3,330 ITS sequences of 739 species in 213 genera (66 curated species complexes), with the
reporting map, the k-mer index, the calibrated thresholds and the public notes; every file is listed with its
SHA-256 in `src/data/ref_manifest.json`.

- Sequences: GenBank (NCBI), type material preferred, marked `(T)` in the FASTA header.
- Names: checked against MycoBank (current name and synonyms).
- Display names follow the recommendations for medically important fungi of de Hoog et al. (2023).
- Sections and series of *Aspergillus*, *Penicillium* and *Talaromyces* follow Houbraken et al. (2020).

## Citation

An article describing BarcodeID is in preparation. The reference will be added here when it is published.

## Contact

Tran Tuan Khoi. Questions and problems can be reported as issues of this repository.

## References

- de Hoog S, Walsh TJ, Ahmed SA, et al. A conceptual framework for nomenclatural stability and validity of medically
  important fungi: a proposed global consensus guideline for fungal name changes supported by ABP, ASM, CLSI, ECMM,
  ESCMID-EFISG, EUCAST-AFST, FDLC, IDSA, ISHAM, MMSA, and MSGERC. J Clin Microbiol. 2023;61(11):e0087323.
  doi:10.1128/jcm.00873-23
- Houbraken J, Kocsubé S, Visagie CM, et al. Classification of Aspergillus, Penicillium, Talaromyces and related
  genera (Eurotiales): an overview of families, genera, subgenera, sections, series and species. Stud Mycol.
  2020;95:5-169. doi:10.1016/j.simyco.2020.05.002

## Tests

```bash
cd src
pip install --require-hashes -r requirements-dev.lock
python -m pytest tests
```

## License

Apache License, Version 2.0 (see `LICENSE`).
