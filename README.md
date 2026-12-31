# SeqVerdict

A research tool that reads VCF files and uses the local DNA language model
([Carbon-X](https://huggingface.co/HuggingFaceBio/Carbon-X)) to classify each variant as benign or pathogenic.
It exports an Excel file containing every VCF record and its verdict. SeqVerdict supports germline and somatic variants,
and both GRCh38 (hg38) and hg19.

**For research only. Not a diagnostic tool, not a medical device, not clinically validated.**

- All processing takes place on your computer (using the CPU or a graphics card via [llama.cpp](https://github.com/ggml-org/llama.cpp)).
  Your VCF files and results never leave the machine. Internet access is only needed to download files:
  the model from Hugging Face, reference genomes from UCSC, and ClinVar and MANE data from NCBI.
- Optional ClinVar pre-screening: variants with a clear ClinVar classification are assigned that classification from a local
  copy of ClinVar and bypass the model. All other variants are sent to the model.
- Optional gene annotation: gene, transcript, consequence and HGVS notation on MANE transcripts, and a gene list or gene
  panels (from an Excel file) that mark the variants in scope.
- A prebuilt Windows application is available. You can also run SeqVerdict from source on Windows or Linux, either with
  the graphical interface or from the command line.

![SeqVerdict main window](docs/screenshot.png)

## The model: Carbon-X

Carbon-X is an open language model for DNA and natural language with 14.8 billion parameters, built on Qwen3-14B and
released on 22 October 2026 by Hugging Face (organization HuggingFaceBio) together with the Zhongguancun Academy
(Beijing) and the Telethon Institute of Genetics and Medicine (TIGEM) / University of Naples Federico II. A hybrid
tokenizer represents DNA as fixed 6-base tokens alongside the normal text vocabulary, so one model can read text and
DNA sequences together and answer questions about them, including whether a variant in a sequence window looks
benign or pathogenic. The model weights, the complete training dataset (FineDNA, 955 GB) and the training recipes
are published under Apache-2.0, which is what makes a fully offline tool like SeqVerdict possible.

SeqVerdict is an independent application. Its author is not affiliated with the Carbon-X project or with the
organizations behind it (Hugging Face, Zhongguancun Academy, TIGEM) and did not contribute to the model's
development. Carbon-X is used only as the classification component of this tool.

Sources:

- [Carbon-X model card](https://huggingface.co/HuggingFaceBio/Carbon-X) and
  [FineDNA training dataset](https://huggingface.co/datasets/HuggingFaceBio/FineDNA) (Hugging Face)
- [Training code and recipes](https://github.com/huggingface/carbon) (GitHub: huggingface/carbon)
- L. Ben Allal et al., *Carbon: Decoding the Language of Life*, bioRxiv 2026 – technical report of the Carbon model
  family (Carbon-X itself has no separate paper):
  [DOI 10.64898/2026.05.22.727119](https://www.biorxiv.org/content/10.64898/2026.05.22.727119v1)
- MarkTechPost, 25 October 2026: [Hugging Face Releases Carbon-X, a 14B Open DNA Language
  Model](https://www.marktechpost.com/2026/10/25/hugging-face-carbon-x-14b-dna-language-model)

## How it works

1. Each VCF record is split into alleles. Records without an assessable variant (ALT `.`, `<DEL>`, `*` …) are kept and
   marked as "not assessable". The REF base is checked against the reference genome.
2. Optional: each allele is normalized (shortest representation, left-aligned) and looked up in ClinVar. A variant is
   considered **clear** only if there is exactly one ClinVar record, its germline classification is pathogenic, likely
   pathogenic, benign or likely benign (or a combined term), it has at least 2 review stars, and ClinVar's somatic fields
   (ONC, SCI) do not contradict that classification. Clear variants receive ClinVar's classification and are not sent
   to the model.
3. All other variants are sent to Carbon-X as a pair of DNA sequences (reference and variant), covering ±2000 bases
   around the variant on the plus strand. The model answers "benign" or "pathogenic". `P_pathogenic` is calculated from
   the probabilities of the first answer word. It is not calibrated and is intended only for sorting.
4. Results are saved after every variant in a `.jsonl` file alongside the VCF, so a run can be cancelled and resumed.
   The Excel file `<VCF name>.<model file>.xlsx` is saved in the same directory.

The model sees only the sequence; it receives no gene information or annotations. It can miscount bases, and any optional
reasoning text may describe the variant incorrectly.

## Windows: download and start

1. Download `SeqVerdict-<version>-windows.zip` from [Releases](../../releases), unpack it (a local drive is recommended),
   and double-click `SeqVerdict.exe`. No installation or administrator rights are required. The application is not signed:
   if Windows displays the warning "Windows protected your PC", choose "More info" → "Run anyway".
2. The package does not include a model or reference genomes. On first launch, the "Download…" dialog opens. It offers:
   - Carbon-X **Q5_K_M** (11.1 GB, recommended), Q8_0 (15.8 GB, for graphics cards with more memory) or Q4_K_M (9.6 GB)
   - reference genomes hg38 and hg19 from UCSC (about 0.8 GB each)
   - optional ClinVar data for GRCh38 from NCBI (about 200 MB; the search index requires about 300 MB of additional space)
   - optional MANE data for GRCh38 from NCBI (11.5 MB, from version 0.5.10) for the
     [gene annotation and the gene list](#gene-annotation-and-gene-list-optional)

   Every file is verified (SHA-256 for models and MANE, MD5 for genomes and ClinVar). Downloads can be resumed. To set up the
   application without an internet connection, download the files in a browser and select them using "Use a file…".
3. Select a VCF file and click Start. The first time you use a graphics card, a brief device test (1–5 min) selects the
   faster option: the graphics card via Vulkan or the CPU.

The package README (`README.txt`) explains all buttons, columns and folders.

## Run from source (Windows or Linux)

Requirements: Python 3.12 or newer (tested with 3.12 and 3.14), with tkinter for the graphical interface
(on Linux, for example, install the `python3-tk` package), and llama.cpp release **b13368**
([release page](https://github.com/ggml-org/llama.cpp/releases/tag/b13368); file names and SHA-256 checksums are listed in
`seqverdict/llama_version.json`). Other llama.cpp builds may work, but have not been tested.

The program expects its data directories **one level above** the `seqverdict/` source folder, in the repository root:

```
SeqVerdict/
  seqverdict/          source code
  llama/cpu/           llama-server for the CPU
  llama/vulkan/        llama-server with Vulkan (optional, graphics card)
  models/              carbon-x-*.gguf
  genome/              hg38.2bit, hg19.2bit
  sources/clinvar/     ClinVar file and index per week (optional)
  mane/                two MANE files for the gene annotation (optional)
```

Linux:

```sh
git clone https://github.com/pt7777/SeqVerdict.git
cd SeqVerdict
python3 -m venv .venv && .venv/bin/pip install -r seqverdict/requirements.txt
mkdir -p llama/cpu llama/vulkan
tar -xzf llama-b13368-bin-ubuntu-x64.tar.gz -C llama/cpu --strip-components=1
tar -xzf llama-b13368-bin-ubuntu-vulkan-x64.tar.gz -C llama/vulkan --strip-components=1   # optional
.venv/bin/python seqverdict/seqverdict_gui.py
```

Windows (PowerShell): create the environment with `py -m venv .venv`, then install the requirements with
`.venv\Scripts\pip install -r seqverdict\requirements.txt`. Unpack `llama-b13368-bin-win-cpu-x64.zip` into
`llama\cpu\` and `llama-b13368-bin-win-vulkan-x64.zip` into `llama\vulkan\`. Start the program with
`.venv\Scripts\python seqverdict\seqverdict_gui.py`.

The graphical interface downloads the model, reference genomes, ClinVar and MANE data as described above.

### Command-line use (without the GUI)

Download the model and reference genome manually (checksums are listed in `seqverdict/seqverdict_download.py`):

```sh
mkdir -p models genome
curl -L -o models/carbon-x-q5_k_m.gguf https://huggingface.co/HuggingFaceBio/Carbon-X-GGUF/resolve/main/carbon-x-q5_k_m.gguf
curl -L -o genome/hg38.2bit https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit
.venv/bin/python seqverdict/clinvar_stage.py download --assembly genome/hg38.2bit       # optional ClinVar pre-stage
.venv/bin/python seqverdict/seqverdict_core.py sample.vcf.gz --check-only               # genome version, REF check
.venv/bin/python seqverdict/seqverdict_core.py sample.vcf.gz --llama-server llama/cpu/llama-server \
    --model-file models/carbon-x-q5_k_m.gguf --clinvar auto
```

To use a graphics card, add `--llama-server llama/vulkan/llama-server --gpu`. For all available options, run
`seqverdict_core.py --help`.

## Gene annotation and gene list (optional)

With the MANE data, the `MANE_…` columns of the Excel file show the gene, transcript (Ensembl and RefSeq), consequence, and
HGVS c. and p. notation on MANE transcripts. This works for GRCh38 only. The data are two files (11.5 MB in total) of
[MANE release 1.5](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5) in `mane/`.

Terms and notation follow Ensembl VEP, with a few differences where VEP's notation is not HGVS. From version 0.5.11, for
example, a frame shift in the stop codon is written as an extension (`p.Ter212GluextTer6`), because the protein gets longer;
VEP writes `p.Ter212=`. The top of `mane.py` lists all differences.

A gene list is a text file with one gene symbol per line or, from version 0.5.11, one or more
[panels from an Excel file](#gene-panels-from-an-excel-file). The column `Gene_List` then shows `in scope` for variants in an
exon of a listed gene, with each exon widened by 50 bases on both sides. Variants elsewhere are
`in scope (known position)` if ClinVar links them to a listed gene with a (likely) pathogenic or a comparable somatic
classification, otherwise `outside`. The `Run` sheet states the exact rule. No variant is left out of the Excel file.

These columns are for display only. They change neither the ClinVar pre-screening nor the model's verdict.

**Graphical interface** (from version 0.5.10): "Download…" → "MANE 1.5 (NCBI), GRCh38" fetches both files. "Gene list…" in
the main window selects a text file or an Excel file with panels. From version 0.5.11, "Advanced settings…" → "Gene list"
changes the 50 bases (0 to 1000). For a VCF file that is already assessed, "Rewrite Excel" then writes the new columns
without running the model again.

**Command line:** `--mane auto` uses the files in `mane/`; `--gene-list` names the gene list and `--gene-pad N` changes the
50 bases. Without the graphical interface, download the two files first:

```sh
mkdir -p mane
curl -L -o mane/MANE.GRCh38.v1.5.ensembl_genomic.gff.gz https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.ensembl_genomic.gff.gz
curl -L -o mane/MANE.GRCh38.v1.5.summary.txt.gz https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.summary.txt.gz
.venv/bin/python seqverdict/seqverdict_core.py sample.vcf.gz --llama-server llama/cpu/llama-server \
    --model-file models/carbon-x-q5_k_m.gguf --clinvar auto --mane auto --gene-list genes.txt
```

### Gene panels from an Excel file

From version 0.5.11, a gene list can also be an Excel file (`.xlsx`) with one column per panel and the panel name above its
genes. The row with the panel names is the first one in which more than half of the used columns contain text, so a title or
a row of counts above it does no harm.

**Graphical interface:** After you choose the file with "Gene list…", a window shows its sheets and panels. Select one or more
panels; a gene in several panels counts once. The file and the sheet are remembered for the next time, the panels are not.

**Command line:** `--panel` names the panel and can be repeated. `--panel-sheet` names the sheet if the file has more than one:

```sh
.venv/bin/python seqverdict/seqverdict_core.py sample.vcf.gz --llama-server llama/cpu/llama-server \
    --model-file models/carbon-x-q5_k_m.gguf --clinvar auto --mane auto \
    --gene-list panels.xlsx --panel-sheet Panels --panel "Solid A" --panel "Solid B"
```

Without `--panel`, the program stops and lists the panels of the sheet.

Previous gene symbols, and newer ones that MANE does not use yet, lead to the MANE gene, for example `FAM46C` to `TENT5C`. This
also applies to text files. The names come from HGNC (`seqverdict/hgnc_names.tsv`); a name that stood for more than one gene is
not translated. If an entry is not a gene symbol itself, its first word counts: `RAF1 (CRAF)` is read as `RAF1`.

The `Run` sheet lists the file, sheet, panels, every translated name and every entry without a gene. This includes cells that
Excel has turned into a date, such as `SEPT9`.

## Speed

Median processing time per variant with Carbon-X Q5_K_M and a sequence context of ±2000 bases. Verdict only; 22 variants,
all processed by the model (ClinVar pre-screening off); llama.cpp b12774. Measured with SeqVerdict 0.5.7 on Windows and
0.5.8 on Linux. Later versions do not change the computation; since 0.5.10, the package contains llama.cpp b13368.

| Hardware | OS | Device | s / variant | ≈ h per 1000 variants |
|---|---|---|---|---|
| Intel Core i5-9400F + AMD Radeon RX 7600 | Windows 11 | graphics card (Vulkan, 23 of 41 layers) | 6.5 | 1.8 |
| Intel Core i5-9400F + AMD Radeon RX 7600 | Linux | graphics card (Vulkan, 26 of 41 layers) | 6.9 | 1.9 |
| AMD Ryzen 7 5800X (8 cores) | Windows 11 | CPU | 30.1 | 8.4 |
| AMD Ryzen 7 5800X (8 cores) | Linux | CPU | 33.4 | 9.3 |
| Intel Core i7-1370P (laptop) | Windows 11 | CPU | 57.2 | 16 |
| Intel Core i5-9400F (6 cores) | Windows 11 | CPU | 76.4 | 21 |
| Intel Core i5-9400F (6 cores) | Linux | CPU | 76.2 | 21 |
| laptop, 8 GB RAM + NVIDIA GTX 1650 (4 GB) | Linux | graphics card (Vulkan, 8 of 41 layers) | 124 | 34 |

Windows and Linux produced the same verdicts (22/22). With 8 GB RAM, the Q5_K_M model (11.1 GB) does not fit in memory
and runs very slowly. CPU processing requires substantially more RAM than the model file itself. Variants classified during
the ClinVar pre-screening do not require model inference time.

## Hit rate

Test set: 1,000 real ClinVar variants from GRCh38, with 200 in each category: pathogenic, likely pathogenic, VUS, likely
benign and benign (928 SNVs, 69 indels, 3 MNVs). The ClinVar classification is the reference label. VUS variants have no
benign/pathogenic reference label and are excluded, leaving 800 variants: 400 pathogenic/likely pathogenic and 400
benign/likely benign. A hit is a "pathogenic" prediction for P/LP or a "benign" prediction for B/LB. Results are for
Carbon-X alone (ClinVar pre-screening off), llama.cpp b12774, using a graphics card.

| Model file | Sequence context (bp) | Hits | Hit rate | Sensitivity | Specificity |
|---|---|---|---|---|---|
| Q5_K_M (default) | ±2000 (default) | 600/800 | **75 %** | 81 % | 69 % |
| Q8_0 | ±2000 | 602/800 | 75 % | 78 % | 72 % |
| Q8_0 | ±500 | 552/800 | 69 % | 60 % | 78 % |
| Q4_K_M | ±500 | 535/800 | 67 % | 55 % | 79 % |

- Q5_K_M and Q8_0 perform similarly with a ±2000-base context (McNemar p = 0.88). For Q8_0, ±2000 performs better than
  ±500 (p < 0.001).
- CPU and graphics card predictions match for 730 of 737 variants (Q8_0, ±500).
- Other prompt formats (variant position given as text or marked in the sequence) performed close to chance (46–52 %) and
  are not used.

**ClinVar pre-screening.** Of the 4,621,475 alleles in ClinVar GRCh38 (release 2026-11-29), 458,322 (9.9 %) meet the
**clear** criteria above and are assigned ClinVar's classification. In a set of 22 somatic hotspot variants, 14 met the
criteria.

In the 1,000-variant test set, 666 variants met the clear criteria (a higher share than in ClinVar overall, because the
set was sampled evenly across classes). Of the 134 pathogenic or benign variants passed on to the model, it classified
113 correctly (84 %): 107 of 128 pathogenic/likely pathogenic (84 %) and 6 of 6 benign/likely benign. Too few benign
variants remain to estimate specificity. For 79 of the 128 pathogenic variants, the reference label comes from ClinVar's
somatic oncogenicity field (63 correct, 80 %). A combined hit rate of pre-screening plus model is not reported, because
ClinVar is both the pre-screening source and the reference label.

**Limitations.** ClinVar is a collection of submissions, not a verified ground truth. The test variants come from ClinVar.
Carbon-X's complete training dataset (FineDNA) is public and does not list ClinVar as a source, so training on ClinVar is
not documented. However, FineDNA does contain variant-effect examples (single-nucleotide variants labelled benign or
pathogenic) whose label origin is not documented, and the described decontamination of the training data covers
Carbon-X's own benchmarks, not ClinVar. Overlap between training and test variants therefore cannot be ruled out, and
the hit rates may be optimistic. The test set is mostly germline, and hg19 was not tested. On its own benchmarks, the
model documentation reports 70–85 % on variant-effect tasks (FrontierVEP 70.4 %, BioReason Coding 74.9 %, BioReason
Non-SNV 85.1 %) and 29.8 % on GenomeQA splice-site questions.

## Tests

```sh
.venv/bin/pip install -r seqverdict/requirements-test.txt     # Pillow, used only for GUI smoke-test screenshots
.venv/bin/python seqverdict/test_core.py
.venv/bin/python seqverdict/test_clinvar_stage.py
.venv/bin/python seqverdict/test_devices.py
.venv/bin/python seqverdict/test_download.py
.venv/bin/python seqverdict/test_mane.py
.venv/bin/python seqverdict/test_mane_stage.py
.venv/bin/python seqverdict/test_gene_lists.py
.venv/bin/python seqverdict/smoke_test_gui.py                  # needs a display (Linux without one: xvfb-run -a)
```

The tests use a fake llama-server (`fake_server.py`), so no model is needed. If `genome/hg38.2bit` and `genome/hg19.2bit`
are present, `python seqverdict/make_testdata.py create` first builds test VCF files from the real reference genomes.
Otherwise, tests that require those files or other large test data are skipped.

`test_mane.py` covers `mane.py`, which annotates variants on MANE transcripts (consequence, HGVS c. and p. notation)
following the rules of Ensembl VEP, apart from the differences named above. `test_mane_stage.py` covers the Excel columns
and the gene list built on it, `test_gene_lists.py` the reading of gene lists and panels. Without the two MANE files in
`mane/` or without `genome/hg38.2bit`, the first two run on synthetic data only.

## License

SeqVerdict is licensed under the MIT License; see [LICENSE](LICENSE).

The following components are downloaded separately and are not part of this repository: the Carbon-X model (Apache
License 2.0, HuggingFaceBio), llama.cpp (MIT License), the UCSC reference genomes, ClinVar (NCBI) and MANE (NCBI and
EMBL-EBI). License texts and notes are available in [`seqverdict/licenses/`](seqverdict/licenses/).

The table of previous and newer gene symbols, `seqverdict/hgnc_names.tsv`, is part of this repository. It is made from the
complete gene set of the HUGO Gene Nomenclature Committee ([HGNC](https://www.genenames.org), CC0).
