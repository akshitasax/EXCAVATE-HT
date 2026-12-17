Installation
============

Prerequisites
-------------

Before you begin, ensure you have:

- At least 10 GB of free disk space (for miniconda, EXCAVATE-HT, and genome files)
- A stable internet connection for downloading large genome files
- Administrator/sudo access for initial setup

Set Up
------

Installing miniconda on MacOS/Unix
..................................

1. Go to the miniconda installation website: https://www.anaconda.com/download
2. Click "Skip registration"
3. Navigate to miniconda installers and download the installer for your device
4. Open the downloaded installation file and follow the install instructions. We recommend installing to your own user directory rather than for all users of the computer.
5. Open a new terminal window and verify the installation was successful by checking that ``(base)`` appears at the beginning of your command prompt. This indicates the base conda environment is active.

Installing miniconda on Windows
................................

Some packages needed to run EXCAVATE-HT (bcftools and bedtools) cannot be easily installed via conda on Windows. Therefore, you must first install WSL (Windows Subsystem for Linux) to use a Linux environment.

**Step 1: Install WSL**

1. Open PowerShell as Administrator (right-click on PowerShell > Run as Administrator)
2. Run:

   .. code-block:: bash

      wsl --install

3. Restart your computer when prompted
4. After restart, open the Ubuntu app from the Start Menu (Ubuntu is automatically installed with WSL)
5. Follow the prompts to create a username and password for your Ubuntu environment

**Step 2: Install miniconda in Ubuntu**

1. In the Ubuntu terminal, download and install miniconda:

   .. code-block:: bash

      wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
      bash Miniconda3-latest-Linux-x86_64.sh

2. Follow the installation prompts (press Enter to review the license, type "yes" to accept, and accept the default installation location)
3. Close and reopen the Ubuntu terminal
4. Verify installation by checking that ``(base)`` appears at the beginning of your command prompt

**Important note for Windows users:** To access your Windows filesystem from Ubuntu, use the ``/mnt/`` prefix. For example:

- Windows path: ``C:\Users\YourUsername\Downloads``
- Ubuntu path: ``/mnt/c/Users/YourUsername/Downloads``

To find your Windows username, open Command Prompt on Windows and run ``echo %USERNAME%``.

Create a working directory
...........................

Create a directory to store all files for your EXCAVATE-HT analysis. For example:

**On Mac/Linux:**

.. code-block:: bash

   mkdir -p ~/Downloads/excavate-ht
   cd ~/Downloads/excavate-ht

**On Windows (in Ubuntu terminal):**

.. code-block:: bash

   mkdir -p /mnt/c/Users/YourUsername/Downloads/excavate-ht
   cd /mnt/c/Users/YourUsername/Downloads/excavate-ht

Replace ``YourUsername`` with your actual Windows username.

Clone the EXCAVATE-HT repository
.................................

Clone the repository to get the source code and environment configuration file:

.. code-block:: bash

   git clone https://github.com/akshitasax/EXCAVATE-HT.git
   cd EXCAVATE-HT

Create and activate the excavate-ht conda environment
.....................................................

The repository includes an ``environment.yml`` file that specifies all required dependencies. Use it to create a dedicated conda environment:

1. Create the environment (this may take several minutes):

   .. code-block:: bash

      conda env create -f environment.yml

2. Activate the environment:

   .. code-block:: bash

      conda activate excavate-ht

3. Your terminal prompt should now show ``(excavate-ht)`` instead of ``(base)``, indicating the environment is active.

**The environment includes:**

Python dependencies:

- Python >= 3.9, < 3.13
- numpy
- pandas
- biopython
- regex
- pyfaidx
- lightgbm
- seqfold

External tools:

- bedtools
- bcftools
- guidescan (GuideScan2) for off-targets analysis

Install EXCAVATE-HT
...................

With the excavate-ht environment activated, install EXCAVATE-HT in editable mode:

.. code-block:: bash

   pip install -e .

Verify the installation was successful:

.. code-block:: bash

   excavate-ht --help

If you see the help message, installation was successful!

Prepare input data files
-------------------------

Set up input directory
......................

Create a subdirectory in your working folder to store input files:

.. code-block:: bash

   cd ~/Downloads/excavate-ht  # or your working directory
   mkdir -p input_data
   cd input_data

Download required files
.......................

You will need the following files for your analysis:

**1. Chromosome-specific FASTA file**

To download an individual chromosome:

1. Go to https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.26/
2. Click on your chromosome of interest
3. Click either the RefSeq or GenBank blue link
4. Click "FASTA" under the page title
5. Click "Send to:" at the top right > Complete record > File > ensure format is FASTA > Create file
6. Rename the downloaded file to something descriptive (e.g., ``chr1_sequence.fasta``)

**2. Cell line VCF files**

Download both the compressed VCF file and its index:

- ``cell-line.vcf.gz``
- ``cell-line.vcf.gz.tbi``

**3. Population VCF files**

Download population variant data (e.g., from the 1000 Genomes Project: https://hgdownload.soe.ucsc.edu/gbdb/hg38/1000Genomes/)

You'll need:

- ``population.vcf.gz``
- ``population.vcf.gz.tbi``

**Note:** Genome files can be large (several GB). Download times will vary based on your internet connection.

Expected directory structure
............................

After setup, your directory structure should look like this:

.. code-block:: text

   ~/Downloads/excavate-ht/
   ├── EXCAVATE-HT/
   │   ├── environment.yml
   │   ├── (other repository files)
   ├── input_data/
   │   ├── chr1_sequence.fasta
   │   ├── cell-line.vcf.gz
   │   ├── cell-line.vcf.gz.tbi
   │   ├── population.vcf.gz
   │   └── population.vcf.gz.tbi
   └── output_results/

Using EXCAVATE-HT
-----------------

EXCAVATE-HT can be run in two modes: ``generate`` and ``pair``.

To see detailed help for each mode:

.. code-block:: bash

   excavate-ht generate --help

.. code-block:: bash

   excavate-ht pair --help

For parameter descriptions and usage examples, see the full documentation.

Off-target Analysis Setup
-------------------------

``--off-targets`` uses GuideScan2 to count, for each guide, the genome sites that match it with 0, 1, 2 and 3 mismatches, on both strands and across the whole genome. The counts are written to the columns ``offtargets_0mm`` to ``offtargets_3mm``. Use ``--offtarget-mismatches`` to change the maximum number of mismatches. A guide that matches the reference genome counts its own site at 0 mismatches.

For SpCas9 guides that are 20 nt long with an NGG PAM, EXCAVATE-HT also adds the GuideScan2 ``specificity`` score. For other enzymes and guide lengths the column is not added.

GuideScan2 needs a genome index. You can use an index you already have, or have EXCAVATE-HT build one from a genome FASTA.

Which genome FASTA to use
.........................

We recommend the NCBI GRCh38 no-ALT analysis set:

https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz

It contains the chromosomes, the mitochondrial genome and the unlocalized and unplaced scaffolds, but no ALT contigs. ALT contigs duplicate parts of the primary chromosomes, so they can add extra off-target sites. Chromosome names are in the ``chr1`` style (for example ``chr19``). According to NCBI's `README <https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/README_analysis_sets.txt>`_ for this file, it also includes an EBV sequence and hard-masks some duplicated regions.

GENCODE's GRCh38 primary assembly is another source:

https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/latest_release/GRCh38.primary_assembly.genome.fa.gz

It also has no ALT contigs and uses ``chr1``-style names, and it has no EBV sequence. The link points to GENCODE's latest release, so the file changes when a new release comes out.

Both downloads are gzip-compressed. Decompress them before use, because neither EXCAVATE-HT nor GuideScan2 can read compressed FASTA files:

.. code-block:: bash

   gunzip GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz

This applies to any FASTA you give to ``--genome_fa`` or ``--chrom_fa``.

Option A: Use an existing GuideScan2 index
...........................................

Give the path of the index files without the file extension:

.. code-block:: bash

   --genome-index-prefix /path/to/index/hg38

This prefix should correspond to three files: ``hg38.forward``, ``hg38.reverse`` and ``hg38.gs``.

Prebuilt GuideScan2 indices can be downloaded from https://guidescan.com/py/downloads. Put the three index files in one folder and give the file name without the last extension. For example, for the files ``GCF_000001405.39_GRCh38.p13_genomic.fna.index.forward``, ``.reverse`` and ``.gs``, use:

.. code-block:: bash

   --genome-index-prefix /path/to/GCF_000001405.39_GRCh38.p13_genomic.fna.index

This hg38 index was built from the full RefSeq GRCh38.p13 FASTA, which includes alternate and patch sequences. Off-target counts for guides in repeated regions can therefore be a little higher than with an index built from the no-ALT genome (Option B).

**Example:**

.. code-block:: bash

   excavate-ht generate \
     --vcf population.vcf.gz \
     --var_type population \
     --chrom_fa chr1_sequence.fasta \
     --locus chr1:11975541-12019490 \
     --cas SpCas9 \
     --off-targets \
     --genome-index-prefix /path/to/index/hg38 \
     -o output_results

Option B: Build an index from a genome FASTA
............................................

If no index is found at ``--genome-index-prefix``, EXCAVATE-HT builds one from the whole-genome FASTA given with ``--genome_fa``. If you leave out ``--genome-index-prefix``, the index is built in ``<outdir>/guidescan_index/`` and reused by later runs with the same output directory.

**Example:**

.. code-block:: bash

   excavate-ht generate \
     --vcf population.vcf.gz \
     --var_type population \
     --chrom_fa chr1_sequence.fasta \
     --locus chr1:11975541-12019490 \
     --cas SpCas9 \
     --off-targets \
     --genome_fa /path/to/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna \
     -o output_results

On-target Scoring
-----------------

``--on-target`` adds Rule Set 3 on-target scores. Higher scores predict more active guides.

Only SpCas9 guides that are 20 nt long with an NGG PAM are scored. For other enzymes, EXCAVATE-HT prints a warning and adds no columns.

``--tracr`` sets the tracrRNA scaffold used by the model: ``Hsu2013`` (the default), ``Chen2013`` or ``both``. Choose the scaffold that matches the sgRNA backbone in your library. With ``both``, you get one score column for each scaffold.

**New columns:**

- ``rs3_30mer_context``: the 30 nt sequence that was scored (4 nt upstream of the guide, the 20-nt guide, the 3-nt PAM and 3 nt downstream). It is taken from the allele-specific sequence the guide was designed on, so variants next to the guide are included.
- ``rs3_score_Hsu2013`` and/or ``rs3_score_Chen2013``: the Rule Set 3 score.

Guides too close to the start or end of the sequence to have a full 30 nt context are left blank.

Notes and Requirements
......................

**Requirements:**

- GuideScan2 is installed with the conda environment (``guidescan`` must be on your PATH).
- The index must cover the whole genome. An index of a single chromosome still runs, but gives a warning because the counts are not genome-wide.

**Behavior:**

- Before the search, EXCAVATE-HT compares the index with your chromosome sequence and stops if they look like different assemblies.
- Use ``--offtarget-threads`` to set the number of threads. It defaults to ``NSLOTS`` if that is set (HPC environments), otherwise 4.

**Storage and time:**

- Building an index for a human genome takes about 30 minutes and about 13 GB of memory.
- ``guidescan index`` also writes two helper files (``.forward.dna`` and ``.reverse.dna``) next to the FASTA. Each is about the size of the FASTA.

Credits
-------

EXCAVATE-HT uses the following published tools. Please cite them if you use the corresponding options.

- Off-target analysis: GuideScan2 (MIT license). Schmidt et al., "Genome-wide CRISPR guide RNA design and specificity analysis with GuideScan2", Genome Biology 26 (2025).
- On-target scoring: Rule Set 3. DeWeirdt et al., "Accounting for small variations in the tracrRNA sequence improves sgRNA activity predictions for CRISPR screening", Nature Communications 13, 5255 (2022). EXCAVATE-HT runs the Rule Set 3 model from the `rs3 <https://github.com/gpp-rnd/rs3>`_ package (Apache-2.0), with feature code adapted from `sglearn <https://github.com/gpp-rnd/sglearn>`_ (MIT), so that it works with current versions of its dependencies. The scores are identical to those from the rs3 package.

Troubleshooting
---------------

**Issue: (base) doesn't appear after installing miniconda**

- Close and reopen your terminal
- If still not showing, run: ``conda init`` and restart your terminal

**Issue: conda: command not found**

- The conda installation directory may not be in your PATH. Run the installer again and ensure you answer "yes" when asked to initialize conda.

**Issue: Environment creation fails**

- Ensure you have a stable internet connection
- Try: ``conda clean --all`` then retry ``conda env create -f environment.yml``

**Issue: Permission denied errors on Windows/WSL**

- Make sure you're working in a directory you have write access to (like ``/mnt/c/Users/YourUsername/``)

**Issue: Cannot find environment.yml**

- Ensure you're in the EXCAVATE-HT directory: ``cd EXCAVATE-HT``
- Verify the file exists: ``ls environment.yml``

For additional help, please open an issue on the GitHub repository.