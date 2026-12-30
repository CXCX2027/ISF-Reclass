# ISF-ReClass

ISF-ReClass flags nodes in mass spectrometry data that may result from in-source fragmentation (ISF). It lists possible parent ions and confidence levels.

## 1. Prepare the files

Install Python 3.9 or later. Extract the GNPS archive, copy the files below into the folder containing `ISF-ReClass.py`, and rename them as shown.

| File | Where to find it in the extracted GNPS archive | Rename to |
| --- | --- | --- |
| Feature table | CSV file in `quantification_table_reformatted/` | `features.csv` |
| MS/MS spectra | `spectra/specs_ms.mgf` | `spectra.mgf` |
| Molecular network | File ending in `-main.graphml` in the root folder | `network.graphml` |

The feature table must include node IDs and m/z values. Include retention times and peak areas for each sample when available.

## 2. Run the analysis

Open PowerShell in the script folder. If you have all three files, run this command.

```powershell
python ISF-ReClass.py --feature-table features.csv --mgf spectra.mgf --cytoscape-network network.graphml --out-dir results
```

## 3. Review the results

Open `results/results_假阳性鉴定结果/` in the script folder.

- **Candidate pairs** (`*_candidates_report.csv`) lists suspected fragments, possible parent ions, scores, and confidence levels.
- **Node reclassification** (`*_node_reclassification.csv`) lists the recommended parent and annotation guidance for each candidate node.
- **Analysis report** (`*_candidates_report.md`) summarizes candidate counts, the distribution of confidence levels, and how the program interpreted the input files.
