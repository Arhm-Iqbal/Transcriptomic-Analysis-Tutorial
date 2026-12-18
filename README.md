# Transcriptomic analysis for beginners

How often can we detect RNA from a particular gene in mouse neurons? In this tutorial you’ll look up *Sstr5* in a published brainstem dataset, check the answer by hand and save a table you can open in Excel.

**[Download the tutorial ZIP](https://github.com/Arhm-Iqbal/Transcriptomic-Analysis-Tutorial/archive/refs/heads/main.zip)** &nbsp; · &nbsp; **[Open the printable SOP](Transcriptomic_Analysis_SOP.pdf)**

## Start here

Use a laptop or desktop with Chrome or Edge. You can do the whole exercise without programming, installing software or signing in.

1. Download the ZIP above. On Windows, right-click it and choose **Extract All**. On a Mac, double-click it.
2. Open the extracted folder and double-click **Start.html**. Keep the other files beside it. Opening the file on GitHub shows its code.
3. Leave **Worked example** selected. Choose **Sstr5** and click **Show results**.
4. Find **All mice**. You should see **147 of 49,392 neuronal nuclei (0.30%)** from 20 mice.
5. Click **Save CSV** for a spreadsheet or **Print results** for a paper copy. Try **Sstr2** next. What changed, the number of nuclei examined or the number with detectable RNA?

The first exercise uses saved summaries from the study. Once you’ve extracted the folder it works offline.

## Calculate a result from the study files

The study authors measured RNA in individual nuclei from the mouse dorsal vagal complex, a region of the brainstem. They shared their data through the Gene Expression Omnibus (GEO). This exercise starts with their processed measurements and cell labels.

1. In **Start.html**, select **Use GEO files**. Click both download links. Leave the two files compressed and keep their original names.
2. Use **Choose File** beside each field to select the corresponding download.

   | Field | File to choose | What it tells you |
   | --- | --- | --- |
   | Metadata | [GSE166648_snRNA_metadata.csv.gz](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE166nnn/GSE166648/suppl/GSE166648_snRNA_metadata.csv.gz) | Which mouse and cell type each nucleus came from |
   | Normalized expression | [GSE166648_snRNA_normdata.csv.gz](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE166nnn/GSE166648/suppl/GSE166648_snRNA_normdata.csv.gz) | The RNA measurement for each gene and nucleus, about 685 MB |

3. Enter **Sstr5**, click **Run analysis** and check for **Calculated from GEO files**. The numbers should match the worked example.
4. Click **Save CSV**. Look in Downloads for `GSE166648_Sstr5_files.csv`. The saved example has `_example.csv` at the end instead.
5. Change just the gene symbol and run again. Try **Gad1** as a check outside the four saved examples. You should get **2,870 of 49,392 (5.81%)**.

The browser reads the selected files on your computer. This tool is specific to [GSE166648](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166648). It does not process raw sequencing reads or perform differential expression tests.

## Read the table

A nucleus counts as **detected** when its normalized value for the selected gene is greater than zero. A zero can occur when the experiment misses a transcript.

| Question | Column | *Sstr5* in all mice |
| --- | --- | --- |
| What fraction of all neuronal nuclei had detectable RNA? | Pooled % | 147 ÷ 49,392 × 100 = **0.30%** |
| What was the average detection rate across mice? | Mouse mean % | Calculate a percentage for each mouse, then average the 20 percentages. **0.29%** |
| How large was the RNA signal? | `mean_normalized` in the CSV | **0.003589** in the study’s normalized units, including zeros |

Mice contributed different numbers of nuclei. The pooled percentage gives more weight to mice with more nuclei. The mouse mean gives each mouse equal weight. **All mice** combines the saline, semaglutide and weight-matched groups. Count each mouse once.

These summaries describe RNA detection. They cannot tell you whether a treatment changed expression, how much receptor protein was present or where a drug acts.

## If you get stuck

- **I see code, or the buttons do nothing.** Extract the whole ZIP. Right-click the extracted **Start.html** and choose **Open with** → **Google Chrome** or **Microsoft Edge**.
- **I can’t find the downloads.** Open the [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166648) and look under **Supplementary file**. Choose `normdata` carefully. The smaller `unnormdata` file contains different measurements.
- **The file size or IDs don’t match.** Wait for both downloads to finish. Download fresh copies if a program expanded or resaved them. Keep both `.csv.gz` endings.
- **Gene not found.** Check spelling and capital letters. Try `Sstr5`. A missing gene row and a row of zeros have different meanings.

## Optional programming videos

- [Python for Beginners in 1 Hour — Programming with Mosh](https://www.youtube.com/watch?v=kqtD5dpn9C8) covers variables, comparisons and loops. Look for the comparison `x > 0` in the Python script.
- [Selecting rows and columns in pandas — Corey Schafer](https://www.youtube.com/watch?v=zmdjNSmRXF4) explains how to work with tables. Here, each expression row represents a gene and each column represents a nucleus.

<details>
<summary><strong>Run or reuse the Python analysis</strong></summary>

[analyse.py](analyse.py) adapts the original gene extraction and per-mouse calculations into a standalone script. It uses Python 3.10 or newer and the standard library. No packages are required.

Put the two original GEO downloads in a folder called `data` beside `analyse.py`. Open a terminal in the tutorial folder. On macOS or Linux, run

```sh
python3 analyse.py data --genes Sstr5 Sstr2 --out results.csv
```

On Windows, run

```powershell
py -3 analyse.py data --genes Sstr5 Sstr2 --out results.csv
```

Choose a new filename for each run. The script checks both SHA-256 hashes, verifies nucleus IDs in order, reads the selected gene rows and keeps nuclei labelled `Neurons`. The sample suffixes V, S and W identify the three groups in this study. The CSV includes four rows per gene with full precision percentages and mean normalized expression. The browser adds a source column.

To reproduce the bundled files under new names, run

```sh
python3 analyse.py data --examples --out check_examples.js
python3 build_index.py data --out check_index.js
python3 -m unittest -v
```

[build_index.py](build_index.py) records the compressed file positions for each gene. [analysis.js](analysis.js) uses those positions to read only the relevant sections in the browser. It checks file sizes, nucleus IDs, group totals and the four reference results when selected. The Python script checks the complete files.

For another dataset, revisit its units, sample identifiers, cell labels, study design and definition of detection before reusing the calculations. In particular, a pooled sample may contain several animals.

</details>

## Data and credit

Tutorial by Arhm Iqbal, University of Alberta. Please cite the source study when reporting results.

Ludwig MQ et al. (2021). [A genetic map of the mouse dorsal vagal complex and its role in obesity](https://doi.org/10.1038/s42255-021-00363-1). *Nature Metabolism* 3, 530–545. [GEO accession GSE166648](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166648).

The [MIT license](LICENSE) covers the tutorial software. The printable SOP and the study data are outside that license.
