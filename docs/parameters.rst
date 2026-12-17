Parameters
==========

The command-line interface is installed as ``excavate-ht``.
Run the following in Terminal to print descriptions of parameters (also described below).
.. code-block:: bash

   excavate-ht --help
   excavate-ht generate --help
   excavate-ht pair --help

EXCAVATE-HT Modes
=================

EXCAVATE-HT has two modes: ``generate`` and ``pair``.

excavate-ht generate
--------------------

The ``generate`` mode creates a complete gRNA library using inputted variant data.

Required arguments
~~~~~~~~~~~~~~~~~~

``--vcf``
   Path to the VCF file. Comma-separated if more than one
   (e.g., ``cell_line.vcf.gz,1000genomes.vcf.gz``).
   If using a phased cell-line VCF, put that first.
   *Required.*

``--var_type``
   Variant type: ``cell-line`` or ``population``.
   Can specify multiple, comma-separated
   (e.g., ``cell-line,population1,population2``).
   *Required.*

``--chrom_fa``
   Path to the chromosome FASTA file for your locus of interest
   (e.g., ``chr1sequence.fasta``). Must not be gzip-compressed (decompress ``.gz`` files first).
   *Required unless* ``--genome_fa`` *is given.*

``--locus``
   Genomic locus in format ``chr#:start-end``.
   *Required.*

``-o``, ``--output_dir``
   Output directory for results. Folder name if you are already in the excavate folder.
   *Required.*

Cas protein and PAM configuration
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

You must specify either ``--cas`` OR both ``--pam-list`` and ``--orient``.

``--cas``
   Specify Cas protein. One of:
   ``SpCas9``, ``SpCas9_NG``, ``enAsCas12a``, or ``SaCas9``.

``--pam-list``
   PAM sequences (if not using a supported Cas protein).
   Comma-separated. Use IUPAC codes.
   Required if ``--cas`` is not specified.

``--orient``
   PAM orientation. Choices: ``3prime`` or ``5prime``.
   Required if ``--pam-list`` is specified.

Guide design parameters
~~~~~~~~~~~~~~~~~~~~~~~

``--af-threshold``
   Allele frequency threshold between 0 and 1. A buffer of 0.01 is subtracted from the AF threshold
   to account for rounded values in VCF files.
   *Default:* ``0.1``

``-g``, ``--guide-length``
   Guide length in base pairs.
   *Default:* ``20``

``-m``, ``--max_snppos_in_protospacer``
   Maximum distance (bp) of SNP from PAM sequence.
   *Default:* ``10``

Off-target analysis
~~~~~~~~~~~~~~~~~~~

``--off-targets``
   Run off-target analysis with GuideScan2. Adds the columns ``offtargets_0mm`` to ``offtargets_<N>mm``: the number of genome sites that match each guide with 0 to N mismatches, on both strands and across the whole genome (N is set by ``--offtarget-mismatches``).
   For SpCas9 guides that are 20 nt long with an NGG PAM, a ``specificity`` column is also added. For other enzymes and guide lengths the column is not added.
   *Flag (no value needed).*

``--genome-index-prefix``
   Prefix of a whole-genome GuideScan2 index (e.g., ``/path/to/index/hg38``).
   If the index files are not found, EXCAVATE-HT builds the index at this prefix from ``--genome_fa``.
   *Default:* ``<outdir>/guidescan_index/genome``

``--genome_fa``
   Path to the whole genome FASTA file for your organism. Must not be gzip-compressed (decompress ``.gz`` files first).
   Used to build the GuideScan2 index if one is not found, and as the source of the chromosome sequence if ``--chrom_fa`` is not given.

``--offtarget-mismatches``
   Maximum number of mismatches to count off-targets for.
   *Default:* ``3``

``--offtarget-threads``
   Number of threads for GuideScan2. Defaults to ``NSLOTS`` if set (HPC environments), otherwise 4.

On-target scoring
~~~~~~~~~~~~~~~~~

``--on-target``
   Add Rule Set 3 on-target scores. Only SpCas9 guides that are 20 nt long with an NGG PAM are scored. For other enzymes, a warning is printed and no columns are added.
   Adds ``rs3_30mer_context`` (the 30 nt sequence that was scored: 4 nt upstream of the guide, the 20-nt guide, the 3-nt PAM and 3 nt downstream) and the score column(s) set by ``--tracr``.
   Guides too close to the start or end of the sequence to have a full 30 nt context are left blank.
   *Flag (no value needed).*

``--tracr``
   tracrRNA scaffold used by the Rule Set 3 model: ``Hsu2013``, ``Chen2013`` or ``both``.
   With ``both``, there is one score column for each scaffold (``rs3_score_Hsu2013`` and ``rs3_score_Chen2013``).
   *Default:* ``Hsu2013``

Output options
~~~~~~~~~~~~~~

``--split-phased``
   Enable splitting of gRNA libraries by cell-line phasing.
   *Flag (no value needed).*

``--summary``
   Output a summary table for each gRNA library.
   *Flag (no value needed).*

``--per-vcf``
   Save single-gRNA libraries for each VCF file, split by allele.
   *Flag (no value needed).*

Pairing options
~~~~~~~~~~~~~~~

``--pairing-method``
   Enable pairing of gRNA to output a dual-guide library.
   Choices:

   - ``r``: pair all guides that target different SNPs together (default).
   - ``fp``: pair guides about a fixed point.
   - ``t``: tiled pairing - pair guides that target adjacent variants.

   *Default:* ``r``

``-f``, ``--fixed-points-list``
   One or more fixed points, comma-separated
   (genomic coordinate without chr#, e.g., ``11989251,12002042,...``)
   in your locus to pair guides around.
   Required when using ``--pairing-method fp``.

excavate-ht pair
----------------

The ``pair`` mode pairs an existing single-gRNA library to create a dual-guide library.

Required arguments
~~~~~~~~~~~~~~~~~~

``-i``, ``--input-library``
   Path to input single-gRNA library file.
   *Required.*

``-o``, ``--output_dir``
   Output directory for results. Folder name if you are already in the excavate folder.
   *Required.*

Pairing options
~~~~~~~~~~~~~~~

``--pairing-method``
   Enable pairing of gRNA to output a dual-guide library.
   Choices:

   - ``r``: pair all guides that target different SNPs together (default).
   - ``fp``: pair guides about a fixed point.
   - ``t``: tiled pairing - pair guides that target adjacent variants.

   *Default:* ``r``

``-f``, ``--fixed-points-list``
   One or more fixed points, comma-separated
   (genomic coordinate without chr#, e.g., ``11989251,12002042,...``)
   in your locus to pair guides around.
   Required when using ``--pairing-method fp``.
