MMseqs2 User Guide
==================
<!--- TOC START -->
Table of Contents
-----------------
* [Summary](#summary)
* [Installation](#installation)
* [Getting Started](#getting-started)
   * [Search](#search)
   * [Clustering](#clustering)
   * [Updating a clustered database](#updating-a-clustered-database)
* [System Requirements](#system-requirements)
* [Database Format](#database-format)
* [Overview of Folders in MMseqs](#overview-of-folders-in-mmseqs)
* [Overview of MMseqs2 Commands](#overview-of-mmseqs2-commands)
* [Description of Workflows](#description-of-workflows)
   * [Batch Sequence Searching using mmseqs search](#batch-sequence-searching-using-mmseqs-search)
   * [Clustering Databases using mmseqs cluster](#clustering-databases-using-mmseqs-cluster)
      * [Cascaded Clustering](#cascaded-clustering)
   * [Linear time clustering using mmseqs _linclust_](#linear-time-clustering-using-mmseqs-linclust)
   * [Updating a Database Clustering using mmseqs clusterupdate](#updating-a-database-clustering-using-mmseqs-clusterupdate)
* [Description of Core Modules](#description-of-core-modules)
   * [Computation of Prefiltering Scores using mmseqs prefilter](#computation-of-prefiltering-scores-using-mmseqs-prefilter)
   * [Local alignment of prefiltering sequences using mmseqs align](#local-alignment-of-prefiltering-sequences-using-mmseqs-align)
   * [Clustering sequence database using mmseqs cluster](#clustering-sequence-database-using-mmseqs-cluster)
* [Output File Formats](#output-file-formats)
   * [Prefiltering](#prefiltering)
   * [Alignment](#alignment)
   * [Clustering](#clustering-1)
* [Optimizing Sensitivity and Consumption of Resources](#optimizing-sensitivity-and-consumption-of-resources)
   * [Prefiltering module](#prefiltering-module)
   * [Alignment Module](#alignment-module)
   * [Clustering Module](#clustering-module)
   * [Workflows](#workflows)
* [How to run MMseqs2 on multiple servers using MPI](#how-to-run-mmseqs2-on-multiple-servers-using-mpi)
* [Common questions](#common-questions)
   * [How to set the right alignment coverage to cluster](#how-to-set-the-right-alignment-coverage-to-cluster)
   * [How is MMseqs computing the sequence identity](#how-is-mmseqs-computing-the-sequence-identity)
   * [How to restart a search or clustering workflow](#how-to-restart-a-search-or-clustering-workflow)
   * [How is MMseqs handling low complexity](#how-is-mmseqs-handling-low-complexity)
   * [How to search nucleotides against a protein database](#how-to-search-nucleotides-against-a-protein-database)
   * [How to extract representative sequence from clustering](#how-to-extract-representative-sequence-from-clustering)
   * [How to redundancy filter sequences with identical length and 100x length overlap](#how-to-redundancy-filter-sequences-with-identical-length-and-100-length-overlap)
   * [How to add sequence identities and other alignment information to a clustering result](#how-to-add-sequence-identities-and-other-alignment-information-to-a-clustering-result)
   * [How to manually cascade clusterings](#how-to-manually-cascade-clusterings)
   * [How to create a HHblits database](#how-to-create-a-hhblits-database)
* [Detailed Parameter List](#detailed-parameter-list)
* [Developers Guide](#developers-guide)
   * [Regression test](#regression-test)
   * [Sanitizers](#sanitizers)
* [License Terms](#license-terms)
<!--- TOC END -->

Summary
-------
MMseqs2 (Many-against-Many searching) is a software suite to search and
cluster huge sequence sets. MMseqs2 is open source GPL-licensed software
implemented in C++ for Linux and Mac OS. The software is designed to run
on multiple cores and servers and exhibits very good scalability.
MMseqs2 reaches the same sensitivity as BLAST magnitude faster and which
can also perform profile searches like PSI-BLAST but also 270x faster.

At the core of MMseqs2 are two modules for the comparison of two
sequence sets with each other - the prefiltering and the alignment
modules. The first, prefiltering module computes the similarities
between all sequences in one query database with all sequences a target
database based on a very fast and sensitive k-mer matching stage
followed by an ungapped alignment. The alignment module implements an
vectorized Smith-Waterman-alignment of all sequences that pass a cut-off
for the ungapped alignment score in the first module. Both modules are
parallelized to use all cores of a computer to full capacity. Due to its
unparalleled combination of speed and sensitivity, searches of all
predicted ORFs in large metagenomics data sets through the entire
UniProtKB or NCBI-NR databases are feasible. This could allow for
assigning to functional clusters and taxonomic clades many reads that
are too diverged to be mappable by current software.

MMseqs2 clustering module can cluster sequence sets efficiently into
groups of similar sequences. It takes as input the similarity graph
obtained from the comparison of the sequence set with itself in the
prefiltering and alignment modules. MMseqs2 further supports an updating
mode in which sequences can be added to an existing clustering with
stable cluster identifiers and without the need to recluster the entire
sequence set. We are using MMseqs2 to regularly update versions of the
UniProtKB database clustered down to 30% sequence similarity threshold.
This database is available at
[uniclust.mmseqs.com](https://uniclust.mmseqs.com).

Installation
------------

There are two ways of installing MMseqs: by compiling it or by using a
statically pre-compiled binary.

### Static version

The following command will download the latest MMseqs2 release and extract it.

    $ wget https://mmseqs.com/latest/mmseqs.tar.gz
    $ tar xzvf mmseqs.tar.gz

### Compile

Compiling MMseqs2 from source has the advantage that it will be
optimized to the specific system, which might improve its performance.
To compile mmseqs `git`, `g++` (4.6 or higher) and `cmake` (3.0 or
higher) are needed. Afterwards, the MMseqs2 binary will be located in in
`build/bin/`.

    $ git clone https://github.com/soedinglab/MMseqs2.git
    $ cd mmseqs
    $ mkdir build
    $ cd build
    $ cmake -DCMAKE_BUILD_TYPE=RELEASE -DCMAKE_INSTALL_PREFIX=. ..
    $ make 
    $ make install 

MMseqs2 comes with a bash command and parameter auto-completion, which
can usually activated by pressing the tab key. The bash completion for
subcommands and parameters can be installed by sourcing the
`util/bash-completion.sh` file in your `$HOME/.bash_profile`:

`source path/to/mmseqs/util/bash-completion.sh`

#### Homebrew

If you are using Mac OS you can install MMseqs through [Homebrew](http://brew.sh/) by
executing the following:

```
$ brew install https://raw.githubusercontent.com/soedinglab/mmseqs2/master/Formula/mmseqs.rb --HEAD
```

This will also automatically install the bash completion (you might have
to do brew install bash-completion first). The formula will also work
for [Linuxbrew](http://linuxbrew.sh/).

Getting Started
---------------

Here we explain how to run a search for sequences matches in the query
database against a target database and how to cluster a sequence
database. Test data (a query and a target database for the sequence
search and a database for the clustering) are stored in the `examples`
folder.

### Search

Before searching, you need to convert your FASTA file containing query
sequences and target sequences into a sequence DB. You can use the query
database `examples/QUERY.fasta` and target database `examples/DB.fasta`
to test the search workflow:

    $ mmseqs createdb examples/QUERY.fasta queryDB
    $ mmseqs createdb examples/DB.fasta targetDB

These calls should generates five database files each, e.g. `queryDB`,
`queryDB_h` and its corresponding index file `queryDB.index`,
`queryDB_h.index` and `queryDB.lookup` from the FASTA `QUERY.fasta`
input sequences.

The `queryDB` and `queryDB.index` files contain the amino acid
sequences, while the `queryDB_h` and `queryDB_h.index` file contain the
FASTA headers. The `queryDB.lookup` file contains a list of tab
separated fields that map from the internal identifier to the FASTA
identifiers.

##### Important:

`createdb` splits long sequences into multiple separate entries
automatically. This avoids excessive resource requirements for later
steps. The default value is to split sequences after 32000 residues. The
identifiers of the new entries are suffixed with `_0` to `_(n-1)` for
`N` splits.

For the next step, an index file of the the `targetDB` is computed for a
fast read in. It is recommend to compute the index if the `targetDB` is
reused for several searches.

    $ mmseqs createindex targetDB

This call will create a `targetDB.sk7` file. In this file extension the
letter `s` indicates the use of spaced k-mers and the `k7` shows the
k-mer size of 7.

Then generate a directory for temporary files. MMseqs2 can produce a
high IO on the file system. It is recommend to create this temporary
folder on a local drive.

    $ mkdir tmp

Please ensure that in case of large input databases `tmp` provides
enough free space. For the disc space requirements, see the section
[Disc Space](#disc-space).

The alignment consists of two steps the `prefilter` and `alignment`. To
run the search, type:

    $ mmseqs search queryDB targetDB resultDB tmp

Search as standard does not compute the score only. If you need the
alignment information add the option “-a”.

Then, convert the result database into a BLAST tab formatted
file (similar to running blast with the `-m 8` parameter):

    $ mmseqs convertalis queryDB targetDB resultDB resultDB.m8

The file is formatted as a tab-separated lists with 12 columns: (1,2)
identifiers for query and target, (3) sequence identity, (4) alignment
length, (5) number of mismatches, (6) number of gap openings (7-8, 9-10)
domain start and end-position in query and in target, (11) $E$-value,
and (12) bit score.

### Clustering

Before clustering, convert your FASTA database into the ffindex format:

    $ mmseqs createdb examples/DB.fasta DB

Then, generate a directory for tmp files:

    $ mkdir tmp

Please ensure that in case of large input databases `tmp` provides
enough free space. For the disc space requirements, see the section
[Disk space](#disk-space).

Run the clustering of your database `DB` by executing the following
command. MMseqs2 will return the result database files `DB_clu`,
`DB_clu.index`:

    $ mmseqs cluster DB DB_clu tmp

To generate a TSV formatted output file from the output file, type:

    $ mmseqs createtsv DB DB DB_clu DB_clu.tsv

You can adjust the sequence identity threshold with `–min-seq-id` and
the alignment coverage with `-c`. MMseqs2 will set the sensitivity
parameters automatic based on target sequence identity ( `–min-seq-id`
), if it is not already specified through the `-s` or `–k-score`
parameters.

Sequence information can be added by using createseqfiledb and
result2flat can produce a result.

    $ mmseqs createseqfiledb DB DB_clu DB_clu_seq
    $ mmseqs result2flat DB DB DB_clu_seq DB_clu_seq.fasta

### Updating a clustered database

Having a big database of sequences that you already clustered, you may want to cluster a newer version of your sequence database without re-clustering everything from scratch. Here is an example of how to proceed:

Let's create an older version of the DB.fasta by trimming out some sequences:

    $ cd examples
    $ awk '/^>/{seqCount++;} {if (seqCount <= 19000) {print $0;}}' DB.fasta > DB_trimmed.fasta

Now we create the FFindex sequence databases, and cluster the old (trimmed) database:

    $ mmseqs createdb DB.fasta DB_new
    $ mmseqs createdb DB_trimmed.fasta DB_trimmed
    $ mkdir tmp
    $ mmseqs cluster DB_trimmed DB_trimmed_clu tmp

If you want to update DB_trimmed_clu with the newer version of your database DB_new

    $ rm tmp/*
    $ mmseqs clusterupdate DB_trimmed DB_new DB_trimmed_clu DB_clusterupdate tmp

DB_clusterupdate contains now the fresh clustering of DB_new.

System Requirements
-------------------

MMseqs2 runs on modern UNIX operating systems; it was tested on Linux
and OSX. Alignment and prefiltering modules are using with SSE4.1 and
OpenMP, i.e. MMseqs2 can take advantage of multicore computers.

MMseqs2 needs uses a lot main memory (see section memory requirements).
We offer an option for limiting the memory usage at the cost of longer
runtimes. The database is split into chunks and the program only holds
one chunk in memory at any time. For clustering large databases
containing tens of millions of sequences, you should provide enough free
disc space (~500 GB). In section [Optimizing Sensitivity and Consumption of Resources](#optimizing-sensitivity-and-consumption-of-resources), we will discuss the runtime, memory
and disc space consumption of MMseqs2 and how to reduce resource
requirements for large databases.

Database Format
---------------

MMseqs2 works internally with a database format similar to the [ffindex](https://github.com/soedinglab/ffindex_soedinglab)
databases. The format was developed to avoid drastically slowing down
the file system when millions of files need to be written and accessed.
ffindex hides the single files from the file system by storing them as
unstructured data records in a single huge binary *data file*. In
addition to this data file, an ffindex database includes a secondary
file: This *index file* stores for each entry as tab separated line with
an unique accession code, the start position in bytes of the data record
in the ffindex data file, and a record length.

An example index file (file extension `.index`) could look like this.

    10  0   10
    11  10  15  
    12  25  10
    13  35  12

The index contains four entries 10, 11, 12 and 13. The
entries have the offset position 0, 10, 25, 35 and the entry size 10,
15, 10, 12 respectively. The according datafile could look like this:

    PSSLDIRL\0GTLKRLSAHYTPAW\0AEAIFIHEG\0YTHGAGFDNDI\0

Each of the four entries in the index has an corresponding null
terminated data block in the data file.

The MMseqs2 modules `createdb` and `createfasta` do the format
conversion from fasta to the internal database format. `createdb`
generates a ffindex database from a FASTA sequence database. It assigns
each sequences in the faster file sequentially a numerical id. Sequences
that are longer than 32768 are split. `createfasta` converts an
ffindex database to a FASTA formatted text file: the headers are ffindex
accession codes preceded by `>`, with the corresponding dataset from
the ffindex data file following.

However, for a fast access to the particular datasets in very large
databases it is advisable to use the ffindex database directly without
converting. We provided several tools (query, build and apply function
on each entry) to work with ffindex databases at
<http://github.com/soedinglab/ffindex_soedinglab/>. The binary
`ffindex_get` can be used to directly access single records stored in an
ffindex database.

Overview of Folders in MMseqs
-----------------------------

-   `bin`: `mmseqs`

-   `data`: BLOSUM matrices and the workflow scripts (`blastp.sh`,
    `blastpgp.sh`, `cascaded_clustering.sh`, `clustering.sh`)

-   `examples`: test data

-   `util`: Contains the Bash parameter completion script.

Overview of MMseqs2 Commands
----------------------------

MMseqs2 contains three workflows that combine the three core MMseqs2
modules (prefilter, align, and clust) and several other smaller ones.

Workflows:

-   `mmseqs search`: Compares all sequences in the query database with
    all sequences in the target database, using the prefiltering and
    alignment modules. MMseqs2 search supports sequence/sequence,
    profile/sequence or sequence/profile searches.

-   `mmseqs cluster`: Clusters sequences by similarity. It compares all
    sequences in the sequence DB with each other using mmseqs search,
    filters alignments according to user-specified criteria (max.
    E-value, min. coverage,...), and runs mmseqs clust to group similar
    sequences together into clusters.

-   `mmseqs clusterupdate`: MMseqs2 incrementally updates a clustering,
    given an existing clustering of a sequence database and a new
    version of this sequence database (with new sequences being added
    and others having been deleted).

And the three core modules:

-   `mmseqs prefilter:` Computes k-mer similarity scores between all
    sequences in the query database and all sequences in the target
    database.

-   `mmseqs align:` Computes Smith-Waterman alignment scores between all
    sequences in the query database and the sequences of the target
    database whose prefiltering scores computed by `mmseqs prefilter`
    pass a minimum threshold.

-   `mmseqs clust:` Computes a similarity clustering of a sequence
    database based on Smith Waterman alignment scores of the sequence
    pairs computed by `mmseqs align`.

Complete list of all tools

```
Main tools  (for non-experts)
  createdb          	Convert protein sequence set in a FASTA file to MMseqs’ sequence DB format
  search            	Search with query sequence or profile DB (iteratively) through target sequence DB
  cluster           	Compute clustering of a sequence DB (quadratic time)
  createindex       	Precompute index table of sequence DB for faster searches

Utility tools for format conversions
  createtsv         	Create tab-separated flat file from prefilter DB, alignment DB, or cluster DB
  convertalis       	Convert alignment DB to BLAST-tab format, SAM flat file, or to raw pairwise alignments
  convertprofiledb  	Convert ffindex DB of HMM/HMMER3/PSSM files to MMseqs profile DB
  convert2fasta     	Convert sequence DB to FASTA format
  result2flat       	Create a FASTA-like flat file from prefilter DB, alignment DB, or cluster DB

Utility tools for clustering
  clusterupdate     	Update clustering of old sequence DB to clustering of new sequence DB
  createseqfiledb   	Create DB of unaligned FASTA files (1 per cluster) from sequence DB and cluster DB
  mergeclusters     	Merge multiple cluster DBs into single cluster DB

Core tools (for advanced users)
  prefilter         	Search with query sequence / profile DB through target DB (k-mer matching + ungapped alignment)
  align             	Compute Smith-Waterman alignments for previous results (e.g. prefilter DB, cluster DB)
  clust             	Cluster sequence DB from alignment DB (e.g. created by searching DB against itself)
  clustlinear       	Cluster sequences of >70% sequence identity *in linear time*
  clusthash         	Cluster sequences of same length and >90% sequence identity *in linear time*

Utility tools to manipulate DBs
  extractorfs       	Extract open reading frames from all six frames from nucleotide sequence DB
  translatenucs     	Translate nucleotide sequence DB into protein sequence DB
  swapresults       	Reformat prefilter/alignment/cluster DB as if target DB had been searched through query DB
  mergedbs          	Merge multiple DBs into a single DB, based on IDs (names) of entries
  splitdb           	Split a mmseqs DB into multiple DBs
  subtractdbs       	Generate a DB with entries of first DB not occurring in second DB
  filterdb          	Filter a DB by conditioning (regex, numerical, ...) on one of its whitespace-separated columns
  createsubdb       	Create a subset of a DB from a file of IDs of entries
  result2profile    	Compute profile and consensus DB from a prefilter, alignment or cluster DB
  result2msa        	Generate MSAs for queries by locally aligning their matched targets in prefilter/alignment/cluster DB
  result2stats      	Compute statistics for each entry in a sequence, prefilter, alignment or cluster DB

Special-purpose utilities
  diffseqdbs        	Find IDs of sequences kept, added and removed between two versions of sequence DB
  concatdbs         	Concatenate two DBs, giving new IDs to entries from second input DB
  summarizetabs     	Extract annotations from HHblits BAST-tab-formatted results
  gff2db            	Turn a gff3 (generic feature format) file into a gff3 DB
  maskbygff         	X out sequence regions in a sequence DB by features in a gff3 file
  prefixid          	For each entry in a DB prepend the entry ID to the entry itself
  convertkb         	Convert UniProt knowledge flat file into knowledge DB for the selected column types
  summarizeheaders  	Return a new summarized header DB from the UniProt headers of a cluster DB
  extractalignedregion	Extract aligned sequence region
  extractdomains    	Extract highest scoring alignment region for each sequence from BLAST-tab file
```

Description of Workflows
------------------------

### Batch Sequence Searching using `mmseqs search`

For searching a database, query and target database have to be converted
by `createdb` in order to use them in MMseqs. The search can be executed
by typing:

    $ mmseqs search queryDB targetDB outDB tmp

MMseqs2 supports iterative searches which are similar to PSI-BLAST. The
following program call will run two iterations through the database. In
the first iteration sequences are searched against sequence and in the
second one profiles are used to search against sequences.

MMseqs2 will use the output for the first iteration sequence-sequence
search to computes a profile (result2profile). The profile will be used
as input in the next search iteration.

    $ mmseqs search queryDB targetDB outDB tmp --num-iterations 2

This workflow combines the prefiltering and alignment modules into a
fast and sensitive batch protein sequence search that compares all
sequences in the query database with all sequences in the target
database.

Query and target databases may be identical. The program outputs for
each query sequence all database sequences satisfying the search
criteria (such as sensitivity).

MMseqs2 can precompute the prefilter index `createindex` to speed up
subsequence prefilter index read-ins. We recommend to use an index for
iterative searches or if a target database will be reused several times.
However reading the index can be bottle neck when using a network file
systems (NFS). It is recommended to keep the index on a local hard
drive. If storing the index file on a local hard drive is not possible
and the NFS is a bottleneck than do not precompute the index. MMseqs2
will compute an index on the fly which reduces the IO volume by roughly
a factor of seven.

The underlying algorithm is explained in more detail in section
[Computation of Prefiltering Scores using mmseqs prefilter](#computation-of-prefiltering-scores-using-mmseqs-prefilter), and the full parameter list can be found in
section [Search Workflow](#search-workflow).

### Clustering Databases using `mmseqs cluster`

To cluster a database, MMseqs2 needs a sequence database converted with
`createdb` and an empty directory for temporary files. Then, you can run
the clustering with:

    $ mmseqs cluster inDB outDB tmp

and cascaded clustering with:

    $ mmseqs cluster inDB outDB tmp --cascaded

The sensitivity of the clustering can be adjust with the `-s` option.
MMseqs2 will automatically adjust the sensitivity based on the
`–min-seq-id` parameter, if neither `--cascaded` nor `-s` are provided.

    $ mmseqs cluster inDB outDB tmp 

The clustering workflow combines the prefiltering, alignment and
clustering modules into either a simple clustering or a cascaded
clustering of a sequence database. There are two ways to execute the
clustering:

-   The *Simple clustering* runs the linclust, prefiltering, alignment and
    clustering modules with predefined parameters with a single
    iteration.

-   *Cascaded clustering* clusters the sequence database using the
    as first step linclust and then prefiltering, alignment and clustering modules incrementally in
    three steps.

#### Cascaded Clustering

We introduced an extremely fast redundancy filtering preprocessing step
that can cluster sequences of identical length and overlap. It reduces
each sequence to a -letter alphabet, computes a CRC32 hash value for the
full-length sequences, and places sequences with identical hash code
that satisfy the sequence identity threshold into the same cluster.

Afterwards we begin with three the cascaded clustering steps: In the
first step of the cascaded clustering the prefiltering runs with a low
sensitivity of 1 and a very high results significance threshold in order
to accelerate the calculation and search only for hits with a very high
sequence identity. Then alignments are calculated and the database is
clustered. The second step takes the representative sequences of the
first clustering step and repeats the prefiltering, alignment and
clustering steps. This time, the prefiltering is executed with a higher
sensitivity and a lower result significance threshold for catching
sequence pairs with lower sequence identity. In the last step, the whole
process is repeated again with the final target sensitivity. At last,
the clustering results are merged and the resulting clustering is
written to the output database.

Cascaded clustering yields more sensitive results than simple
clustering. Also, it allows very large cluster sizes in the end
clustering resulting from cluster merging (note that cluster size can
grow exponentially in the cascaded clustering workflow), which is not
possible with the simple clustering workflow because of the limited
maximum number of sequences passing the prefiltering and the alignment.
Therefore, we strongly recommend to use cascaded clustering especially
to cluster larger databases and to obtain maximum sensitivity.

### Linear time clustering using `mmseqs linclust`
Linclust can cluster sequences down to 50% pairwise sequence similarity and its runtime scales linearly with the input set size.
Linclust is composed of five stages: 1.) Finding exact k-mer matches with `kmermatcher`, 2.) Hamming distance pre-clustering with `rescorediagonal` and `clust`, 3.) Ungapped alignment filtering with `rescorediagonal`, 4.) Local gapped sequence alignment with `align` and 5.) Clustering using greedy set cover with `clust`.     
Linclust needs a sequence database created by `createdb` and an empty directory for temporary files. Then, you can run
the clustering with the following command:

    $ mmseqs linclust inDB outDB tmp

Increasing the k-mers selected per sequence increases the sensitivity of linclust at a moderate loss of speed. 
Use the paramter `--kmer-per-seq` to increase the number of k-mers selected per sequence. The default is 20 k-mers per sequence. 

The output format of linclust is the same format as in `mmseqs cluster`. See section [Clustering](#clustering-1).

### Updating a Database Clustering using `mmseqs clusterupdate`

To run the updating, you need the old and the new version of your
sequence database in sequence db format, the clustering of the old database
version and a directory for the temporary files:

    $ mmseqs clusterupdate oldDB newDB oldDB_clustering outDB tmp

This workflow efficiently updates the clustering of a database by adding
new and removing outdated sequences. It takes as input the older
sequence database, the results obtained by this older database
clustering, and the newer version of the sequence database. Then it adds
the new sequences to the clustering and removes the sequences that were
removed from the newer database. Sequences which are not similar enough
to any existing cluster will be representatives of new clusters.

Description of Core Modules
---------------------------

For advanced users, it is possible to skip the workflows and execute the
core modules for maximum flexibility. Especially for the sequence search
it can be useful to adjust the prefiltering and alignment parameters
according to the needs of the user. The detailed parameter lists for the
modules is provided in section [Detailed Parameter List](#detailed-parameter-list).

MMseqs2 contains three core modules: prefiltering, alignment and
clustering.

### Computation of Prefiltering Scores using `mmseqs prefilter`

The prefiltering module computes an ungapped alignment score for all
consecutive k-mer matches between all query sequences and all database
sequences and returns the highest score per sequence sequence pairs.

If you want to *cluster* a database, or do an all-against-all search,
the same database will be used on both the query and target side. the
following program call does an all-against-all prefiltering:

    $ mmseqs prefilter inputDB inputDB resultDB_pref

`inputDB` is the base name of the mmseqs databases produced from the
FASTA sequence databases by `mmseqs createdb`, the prefiltering results
are stored in the mmseqs database files `resultDB_pref`
and`prefilterDB.index`.

For *sequence search* two different input databases are usually used: a
query database `queryDB` and a target database `targetDB`, though they
can again be identical. In this case, the prefiltering program call is:

    $ mmseqs prefilter queryDB targetDB resultDB_pref 

MMseqs2 can handle profiles or protein sequences as input for the
`queryDB`.

The prefilter k-mer match stage is key to the high speed and
sensitivity. It detects consecutive similar-k-mer matches that occur
on the same diagonal (positional offset) between query and target
sequence. First we pre-computed a index table for the target database
which contains for each possible k-mer the list of the target
sequences and positions where the k-mer occurs. Query
sequences/profiles are processed one by one. For each overlapping,
spaced query k-mer, a list of all similar k-mers is generated. The
similarity threshold determines the list length and sets the trade-off
between speed and sensitivity. For each similar k-mer we look up the
list of sequences and positions where it occurs. As last step we detect
consecutive double matches on the same diagonals.

For each consecutive k-mer matches an ungapped alignment is computed.
Only the maximal ungapped alignment score for each target is reported.

The sensitivity of the prefiltering can be set using the `-s` option.
Internally, `-s` sets the average length of the lists of similar
k-mers per query sequence position.

-   *Similar k-mers list length*: Low sensitivity yields short similar
    k-mer lists. Therefore, the speed of the prefiltering increases,
    since only short k-mer lists have to be generated and less lookups
    in the index table are necessary. However, the sensitivity of the
    search decreases, since only very similar k-mers are generated and
    therefore, the prefiltering can not identify sequence pairs with low
    sequence identity.

It is furthermore possible to use change the k-mer lengths, which are
used in the prefiltering. Longer k-mers are more sensitive, since they
cause less chance matches. Though longer k-mers only pay off for
larger databases, since more time is needed for the k-mer list
generation, but less time for database matching. Therefore, the database
matching should take most of the computation time, which is only the
case for large databases. As default MMseqs try to compute the optimal
k-mer length based on the target database size.

### Local alignment of prefiltering sequences using `mmseqs align`

In the alignment module, you can also specify either identical or
different query and target databases. If you want to do a clustering in
the next step, the query and target databases need to be identical:

    $ mmseqs algin inputDB inputDB resultDB_pref resultDB_aln 

Alignment results are stored in the database files `resultDB_aln` and
`resultDB_aln.index`.

Program call in case you want to do a sequence search and have different
query and target databases:

    $ mmseqs align queryDB targetDB resultDB_pref resultDB_aln 

This module implements a SIMD accelerated Smith-Waterman-alignment
(Farrar, 2007) of all sequences that pass a cut-off for the prefiltering
score in the first module. It processes each sequence pair from the
prefiltering results and aligns them in parallel, calculating one
alignment per core at a single point of time. Additionally, the
alignment calculation is vectorized using SIMD (single instruction
multiple data) instructions. Eventually, the alignment module calculates
alignment statistics such as sequence identity, alignment coverage and
e-value of the alignment.

### Clustering sequence database using `mmseqs cluster`

For the clustering, you need the input sequence database and the
alignment results for the database:

    $ mmseqs cluster inputDB resultsDB_aln resultsDB_clu

Clustering results are stored in the ffindex database files
`resultsDB_clu` and `resultsDB_clu.index`.

The clustering module offers the possibility to run three different
clustering algorithms by altering the `–cluster-mode` parameter. A
greedy set cover algorithm is the default (`–cluster-mode 0`). It tries
to cover the database by as few clusters as possible. At each step, it
forms a cluster containing the representative sequence with the most
alignments above the special or default thresholds with other sequences
of the database and these matched sequences. Then, the sequences
contained in the cluster are removed and the next representative
sequence is chosen.

The second clustering algorithm is a greedy clustering algorithm
(`–cluster-mode 2`), as used in CD-HIT. It sorts sequences by length and
in each step forms a cluster containing the longest sequence and
sequences that it matches. Then, these sequences are removed and the
next cluster is chosen from the remaining sequences.

The third clustering algorithm is the connected component algorithm.
This algorithm uses the transitivity of the relations to form larger
clusters with more remote homologies. This algorithm adds all proteins
to a cluster, that are reachable in a breadth first search starting at
the representative with the most connections.

Note that we *always* recommend to use the cascaded clustering workflow
instead of the clustering module for larger databases, since the maximum
cluster size is limited to a quite low value otherwise (between 50 and
300 for large databases containing millions of sequences, depending on
the database size). The reasons are the limited result list length in
the prefiltering and alignment modules (the maximum list length
determines the maximum cluster size in the simple clustering workflow)
and the high memory consumption of the clustering for large databases
with many alignment results per query.

Output File Formats
-------------------

Results of MMseqs2 commands are stored in ffindex a like databases
format. All records within those ffindex databases are in plain ASCII
text format.

### Prefiltering

The database accession code is a numerical id of the query which was
sequentially assigned by `createdb`. Each line in the prefiltering
result database record (= one match) has the following format:

    targetID -log(E-value) diagonal

where `targetID` is the database identifier of the matched sequence,
`-log(E-value)` is the ungapped negative logarithmic E-value of the match and `diagonal` is the
diagonal on which the match occurs. Example of a prefiltering. The first
line is a hit at sequence 2 on `diagonal` 0 with a `-log(e-value)` of 71 (e-value 1.46e-31).

    2       71        0
    3       35        0
    5       -2        8

### Alignment

The database accession code is a numerical id of the query which was
sequentially assigned by `createdb`. One line of the alignment results
record has the following format:

    targetID, alnScore, seqIdentity, eVal, qStart, qEnd, qLen, tStart, tEnd, tLen, alnCigar

where `targetID` is the database identifier of the matched sequence,
`alnScore` is the bit score of the alignment in half bits, `seqIdentity`
is the sequence identity [0:1], `eVal` is the e-value of the match
`qStart` is the begin of the alignment in the query `qEnd` is the end of
the alignment in the query, `tStart,tEnd,tLen` is the same for the
target, `alnCigar` describes a compressed alignment (M = Match, I =
insertion, D = deletion). Eg. 373M = 373 x matches. The `alnCigar` is
just included in the result if the option `-a` was used at the search
workflow.

    2 705 1.000 8.771e-207 0  372 373 0  372 373 373M
    5 367 0.595 3.319e-105 29 372 373 21 364 369 52M3I126M3D163M
    3 347 0.565 2.722e-99  13 367 373 20 367 373 10M5I53M3I118M1D166M

The first line with targetID 2 is an identity match. The last sequence 3
has a Smith-Waterman alignment score of 347, the sequence identity 0.565
and the e-value 2.722e-99, the query start and end position is 13,367 of
the total length 373, the target start and end position is 20,367 of the
total length 373, the alignment string is 10M5I53M3I118M1D166M.

### Clustering

Every cluster is stored once (i.e. one result database record per
cluster). Each database record contains the numerical IDs of the
sequences assigned to this cluster, one ID per line. The accession code
in the index file is the ID of the representative sequence of the
cluster. Also the first line per cluster is representatives sequence id.
An example of a cluster record with 3 cluster members:

    2
    5
    3

The id 2 is the representatives sequence while 5 and 3 are members.

Optimizing Sensitivity and Consumption of Resources
---------------------------------------------------

This section discusses how to keep the run time, memory and disc space
consumption of MMseqs2 at reasonable values, while obtaining results
with the highest possible sensitivity. These considerations are relevant
if the size of your database exceeds several millions of sequences and
are most important if the database size is in the order of tens of
millions of sequences.

### Prefiltering module

The prefiltering module can use a lot of resources (memory consumption,
total runtime and disc space), if the parameters are not set
appropriately.

#### Memory Consumption

For maximum efficiency of the prefiltering, the entire database should
be held in RAM. The major part of memory is required for the k-mer
index table of the database. For a database containing `N` sequences
with an average length `L`, the memory consumption of the index lists is
`(N * L * 7) byte`. Note that the memory consumption grows linearly
with the size of the sequence database. In addition, the index table
stores the pointer array and two auxiliary arrays with the memory
consumption of `a^k*8` byte, where `a` is the size of the amino
acid alphabet (usually 21 including the unknown amino acid X) and k is
the k-mer size. The overall memory consumption of the index table is

```
M = (7 * N * L + 8 a^k) byte
```

Therefore, the UniProtKB database version of April 2014 containing 55
million sequences with an average length 350 needs about 71 GB of main
memory.

To limit the memory use at the cost of longer runtimes, the option
`--max-chunk-size` allows the user to split the database into chunks of
the given maximum size.

#### Runtime

The prefiltering module is the most time consuming step. It can scale
from minutes in runtime to days by adjusting the sensitivity setting.
Searching with 647000 protein sequences against 30 Mio Uniprot seqeunces
took around 12 minutes on a 16 cores.

#### Disc Space

The prefiltering results for very large databases can grow to
considerable sizes (in the order of TB) of the disc space if very long
result lists are allowed and no strict ungapped score threshold is set.
As an example, an all-against-all prefiltering run on the 25 Mio
seqeunces with `--max-seqs` 300 yielded prefiltering list with an
average length of 150 and an output file size of 78 GB. One entry needs
roughly 21 byte of space. To compute the worse case hard disk space
usage `S` use the following formular. `N` is the Database sequence size
L is `--max-seqs`.

```
S = (21 * N * L) byte
```

#### Important Options for Tuning the Memory, Runtime and Disc Space Usage

-   The option `-s` controls the sensitivity in the MMseqs2 prefiltering
    module. The lower the sensitivity, the faster the prefiltering
    becomes, though at the cost of search sensitivity.

-   The option `--max-seqs`controls the maximum number of prefiltering
    results per query sequence. For very large databases (tens of
    millions of sequences), it is a good advice to keep this number at
    reasonable values (i.e. the default value 300). For considerably
    larger values of `--max-seqs`, the size of the output can be in the
    range of several TB of disc space for databases containing tens of
    millions of sequences. Changing `--max-seqs` option has no effect on
    the run time.

### Alignment Module

In the alignment module, generally only the total runtime and disk space
are the critical issues.

#### Memory Consumption

The major part of the memory is required for the three dynamic
programming matrices, once per core. Since most sequences are quite
short, the memory requirements of the alignment module for a typical
database are in the order of a few GB.

#### Runtime

The alignment is based on a striped vectorized algorithm which can
process roughly 2 giga cell updates per second (GCUPS). The time to
compute the alignment of two average sized proteins (350 residues) takes
roughly 6.0625E-5 seconds on one CPU. For example computing 23 Mio.
alignments on 8 cores takes 2 minutes.

If a huge amount of alignments have to be calculated, the run time of
the alignment module can become a bottleneck. The run time of the
alignment module depends essentially on two parameters:

-   The option `--max-seqs` controls the maximum number of sequences
    aligned with a query sequence. By setting this parameter to a lower
    value, you accelerate the program, but you may also lose some
    meaningful results. Since the prefiltering results are always
    ordered by their significance, the most significant prefiltering
    results are always aligned first in the alignment module.

-   The option `--max-rejected` defines the maximum number of rejected
    sequences for a query until the calculation of alignments stops. A
    reject is an alignment whose statistics don’t satisfy the search
    criteria such as coverage threshold, e-value threshold etc. Per
    default, `--max-rejected` is set to `INT_MAX`, i.e. all alignments
    until `--max-seqs` alignments are calculated.

#### Disc Space

Since the alignment module takes the results of the prefiltering module
as input, the size of the prefiltering module output is the point of
reference. If alignments are calculated and written for all the
prefiltering results, the disc space consumption is 1.75 times higher
than the prefiltering output size.

### Clustering Module

In the clustering module, only the memory consumption is a critical
issue.

#### Memory Consumption

The clustering module can need large amounts of memory. The memory
consumption for a database containing `N` sequences and an average of
`r` alignment results per sequence can be estimated as

```
M = (6 * N * r) byte
```

To prevent excessive memory usage for the clustering of large databases,
you should use cascaded clustering (`--cascaded` option) which
accumulates sequences per cluster incrementally, therefore avoiding
excessive memory use.

If you run the clustering module separately, you can tune the following
parameters:

-   `--max-seqs` parameter which controls the maximum number of
    alignment results per query considered (i.e. the number of edges per
    node in the graph). Lower value causes lower memory usage and faster
    run times.

-   Alternatively, `-s` parameter can be set to a higher value in order
    to cluster the database down to higher sequence identities. Only the
    alignment results above the sequence identity threshold are imported
    and it results in lower memory usage.

#### Runtime

Clustering is the fastest step. It needs less than an hour for the
clustering of the whole UniProtKB.

#### Disc Space

Since only one record is written per cluster, the memory usage is a
small fraction of the memory usage in the prefiltering and alignment
modules.

### Workflows

The search and clustering workflows offer the possibility to set the
sensitivity option `-s` and the maximum sequences per query option
`--max-seqs`. `--max-rejected` option is set to `INT_MAX` per default.
Cascaded clustering sets all the options controlling the size of the
output, speed and memory consumption, internally adjusting parameters in
each cascaded clustering step.

How to run MMseqs2 on multiple servers using MPI
------------------------------------------------

MMseqs2 can run on multiple cores and servers using OpenMP (OMP) and
message passing interface (MPI). MPI assigns database splits to each
servers and each server computes them using multiple cores (OMP).
Currently `prefilter`, `align`, `result2profile`, `swapresults` can take
advantage of MPI. To parallelize the time-consuming k-mer matching and
gapless alignment stages prefilter among multiple servers, two different
modes are available. In the first, MMseqs2 can split the target sequence
set into approximately equal-sized chunks, and each server searches all
queries against its chunk. Alternatively, the query sequence set is
split into equal-sized chunks and each server searches its query chunk
against the entire target set. Splitting the target database is less
time-efficient due to the slow, IO-limited merging of results. But it
reduces the memory required on each server to
`(7 * N * L * #chunks + 21^k * 8) byte` and allows
users to search through huge databases on servers with moderate memory
sizes. If the number of chunks is larger than the number of servers,
chunks will be distributed among servers and processed sequentially. By
default, MMseqs2 automatically decides which mode to pick based on the
available memory (assume that all machines have the same amount of
memory). Make sure that MMseqs2 was compiled with MPI by using the
`HAVE_MPI=1` flag
(`cmake -DHAVE_MPI=1 -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=. ..`).
Our precomplied static version of MMseqs2 can not use MPI. To search
with multiple server just call the search and add the RUNNER variable.
The TMP folder has to be shared between all nodes (e.g. NFS)

       RUNNER="mpirun -np 42" mmseqs search queryDB targetDB resultDB tmp

For clustering just call the clustering. The TMP folder has to be shared
between all nodes (e.g. NFS)

       RUNNER="mpirun -np 42" mmseqs cluster DB clu tmp

Common questions
----------------

This section describes common questions.


### How to set the right alignment coverage to cluster 
MMseqs has two modes to control the coverage. 

 (1) With `--cov-mode 0 -c [0.0,1.0]` only sequences are clustered that have a sequence length overlap greater than X% of the longer of the two sequences. This coverage mode should be used to cluster full length protein sequences. The multi domain structure of proteins will be most likely preserved when using a coverage > 80% (`-c 0.8`).

For example:

     q: MAVGTACRPA
     t: -AVGTAC---
The coverage of would be 6/10=60%

     q: -AVGTAC---
     t: MAVGTACRPA
The coverage of would be 6/10=60%

 (2) With `--cov-mode 1 -c [0.0,1.0]` (target-cov mode) only sequences are clustered that have a sequence length overlap greater than X% of the target sequence. The target cov mode can be used to cluster protein fragments. To suppress fragments from becoming representative sequences, it is recommended to use `--cluster-mode 2` in conjunction with `--cov-mode 1`.

For example:

     q: MAVGTACRPA
     t: -AVGTAC---

The target coverage would be 6/6=100%

     q: -AVGTAC---
     t: MAVGTACRPA

The target coverage would be 6/10=60%

### How is MMseqs computing the sequence identity
There are two ways MMseqs can compute the sequence identity. 

  (1) the default is based on the local alignment score divided by the maximum length of the two aligned sequence segments;  (see Figure 2 supplement "kClust: fast and sensitive clustering of large protein sequence databases”)

  (2) the fraction of identical residues in the alignment relative to the number of aligned columns including gaps. This option is only activated while using `--alignment-mode 3`.

Both measures produces very similar results.

### How to restart a search or clustering workflow
MMseqs checks if files are already computed in the `tmpDir` and skips already computed results. 
To restart delete temporary result files from the crashing step that were created by MMseqs and restart the workflow with the same program call again. You can recognise the temporary files that should be deleted by their file ending `.[0-9]+`. 

If the job crashed while merging files the can be merged manually using ffindex_build (https://github.com/soedinglab/ffindex_soedinglab). For example, if the merge step of the alignment fails while using 56 threads then the result could be recovered by using the following command.

    for i in $(seq 0 55); do ffindex_build -a aln{,.tmp.index} -d aln.$i  -i aln.index.$i ; done
    LC_ALL=C sort --parallel 28 -n -k 1,1 aln.tmp.index > aln.index


### How is MMseqs handling low complexity
MMseqs uses reduces low complexity effects on the query and target database. 

Query sequences are handled by an amino acid local compositional bias correction. In prefilter and alignment stages we apply a correction to substitution matrix scores assigning lower scores to the matches of amino acids that are overrepresented in the local sequence neighborhood. To switch the compositional bias correction on and off use `--comp-bias-corr`. 

Target sequences low-complexity regions are masked during the prefilter stage. Regions satisfying one of the following criteria are masked out: (1) all 6-mers are under a bit score of 8.75 after amino acid local composition bias correction, (2) four consecutive identical residues, (3) four consecutive 2-mers with at most one mismatch between them, (4) four consecutive 3-mers at most two mismatches. Using GPLv2-licensed code from pfilt ("Getting the most from PSI–BLAST", DT Jones, 2002) and default parameters, we also mask (5) coiled coils and (6) all windows of size 12 that contain only three distinct amino acids. Masking can be controlled with `--mask`.

### How to search nucleotides against a protein database

To search with nucleotide sequences against a protein database the
following protocol can be used.

    mmseqs createdb nucl.fasta nucldb
    mmseqs extractorfs nucldb nucldb_orf --longest-orf --min-length 30 --max-length 48000
    mmseqs translatenucs  nucldb_orf nucldb_orf_aa
    mmseqs search nucldb_orf_aa targetDB resultDB tmp 

First you convert your DNA fasta file to a mmseqs database with
`createdb`. All open reading frames (ORFs) from each six frame can be
extraced by using `extractorf`. This ORFs can be converted into proteins
by `translatenucleotide`.

### How to extract representative sequence from clustering

To extract the representative of a clustering the following commands can
be used.

    mmseqs result2repseq sequenceDB clu clu_rep
    mmseqs result2flat sequenceDB sequenceDB clu_rep clu_rep.fasta --use-fasta-header

### How to redundancy filter sequences with identical length and 100% length overlap.

To redundancy filter sequences of identical length and 100% overlap
`mmseqs clusthash` can be used. It reduces each sequence to a
five-letter alphabet, computes a 64 bit CRC32 hash value for the
full-length sequences, and places sequences with identical hash code
that satisfy the sequence identity threshold into the same cluster.

Example: cluster sequences at 90% sequence identity

    mmseqs clusthash sequenceDB resultDB --min-seq-id 0.9
    mmseqs clust sequenceDB resultDB clusterDB

### How to add sequence identities and other alignment information to a clustering result.

We can add sequence identities and other alignment information to the
clustering result `outDB` by running an additional align step:

    $ mmseqs align sequenceDB sequenceDB resultDB alignDB -a
    $ mmseqs createtsv sequenceDB sequenceDB alignDB align.tsv 

The `-a` parameter computes the whole backtrace. `--alignment-mode 3`
could be used instead if the backtrace is not needed. This would save
disk space. The backtrace is however computed anyway (for the
calculation of the sequence identities) and then discarded.

### How to manually cascade clusterings 
It is possible to cluster the representative sequences of an clustering run and merge the cluDB results with the following workflow. 

    # first clustering run
    mkdir tmp1
    mmseqs linclust sequenceDB clu1 tmp1
    # extract ids of representative sequences from prev. clustering
    awk '{ print  }' "clu1.index" > “order_frag"
    # create a subset of the sequenceDB only with representative sequences
    mmseqs createsubdb "order_frag" sequenceDB “cluSequenceDB”
    # cluster representative sequences
    mkdir tmp2
    mmseqs cluster "cluSequenceDB” clu2 tmp2
    # merge two clusterings in to one results
    mmseqs mergecluster sequenceDB final_clu clu1 clu2
### How to create a HHblits database
One can turn the output of a search (or clustering) into a HH-blits database. You need to have HH-suite properly installed with MPI support. The following procedure creates a HH-blits-compatible database "searchMsa" resulting from the enrichment of sequences of "DBquery" with the sequences of "DBtarget":

    mmseqs search DBquery DBtarget searchOut tmp
    mmseqs result2msa DBquery DBtarget searchOut searchMsa --compress
    ln -s searchMsa_ca3m searchMsa_ca3m.ffdata
    ln -s searchMsa_ca3m.index searchMsa_ca3m.ffindex
    mpirun -np 2 cstranslate_mpi -i searchMsa -o searchMsa_cs219 -A /path/to/cs219.lib -I ca3m

The file /path/to/cs219.lib is provided in the subfolder "data" of your HH-suite installation.

For creating a HHblits database from a clustering, the procedure is almost the same, except that you should create the ffindex files _header and _sequence needed by HHblits (in the "search" case, those files are generated by MMseqs2 since it needs to merge the query and the target DB):

    mmseqs cluster DB clu tmp
    mmseqs result2msa DB DB clu cluMsa --compress
    ln -s cluMsa_ca3m cluMsa_ca3m.ffdata
    ln -s cluMsa_ca3m.index cluMsa_ca3m.ffindex
    ln -s DB_h cluMsa_header.ffdata
    ln -s DB_h.index cluMsa_header.ffindex
    ln -s DB cluMsa_sequence.ffdata
    ln -s DB.index cluMsa_sequence.ffindex
    mpirun -np 2 cstranslate_mpi -i cluMsa -o cluMsa_cs219 -A /path/to/cs219.lib -I ca3m


Detailed Parameter List
-----------------------

### Search Workflow

Compares all sequences in the query database with all sequences in the
target database.

**Usage:**

`mmseqs search <queryDB> <targetDB> <outDB> <tmpDir> [opts]`

**Options:**

`-s [float] Target sensitivity in the range [1:9] (default=4).`

Adjusts the sensitivity of the prefiltering and influences the
prefiltering run time. For detailed explanation see section
[Computation of Prefiltering Scores using mmseqs prefilter](#computation-of-prefiltering-scores-using-mmseqs-prefilter).

`--max-seqs Maximum result sequences per query (default=300)`

Maximum number of sequences passing the prefiltering and alignment per
query. 

`--max-seq-len [int] Maximum sequence length (default=32000).`

The length of the longest sequence in the input database.

`--sub-mat [file] Amino acid substitution matrix file (default: BLOSUM62).`

Substitution matrices for different sequence diversities in the required
format can be found in the MMseqs2 `data` folder.

### Clustering Workflow

Calculates the clustering of the sequences in the input database.

**Usage:**

`mmseqs cluster <sequenceDB> <outDB> <tmpDir> [opts]`

**Options:**

`--cascaded Start the cascaded instead of simple clustering workflow.`

The database is clustered incrementally in three steps and improves the
sensitivity of the clustering greatly compared to the general workflow.
For detailed explanation, see the section [Clustering sequence database using mmseqs cluster](#clustering-sequence-database-using-mmseqs-cluster).

`-s [float] Target sensitivity in the range [2:9] (default=4).`

Adjusts the sensitivity of the prefiltering and influences the
prefiltering run time. For detailed explanation see section
[Computation of Prefiltering Scores using mmseqs prefilter](#computation-of-prefiltering-scores-using-mmseqs-prefilter).

`--max-seqs Maximum result sequences per query (default=300).`

Maximum number of sequences passing the prefiltering and alignment per
query. If the prefiltering result list exceeds the `--max-seqs` value,
only the sequences with the best Z-score pass the prefiltering and are
aligned in the alignment step.

`--max-seq-len [int] Maximum sequence length (default=32000).`

The length of the longest sequence in the database.

`--sub-mat [file] Amino acid substitution matrix file.`

Substitution matrices for different sequence diversities in the required
format can be found in the MMseqs2 `data` folder.

### Updating Workflow

Updates the existing clustering of the previous database version with
new sequences from the current version of the same database.

**Usage:**

`mmseqs clusterupdate <oldDB> <newDB> <oldDB_clustering> <outDB> <tmpDir> [opts]`

**Options:**

`--sub-mat [file] Amino acid substitution matrix file.`

Substitution matrices for different sequence diversities in the required
format can be found in the MMseqs2 `data` folder.

`--max-seq-len [int] Maximum sequence length (default=32000).`

The length of the longest sequence in the database.

### Prefiltering

Calculates k-mer similarity scores between all sequences in the query
database and all sequences in the target database.

**Usage:**

`mmseqs prefilter <queryDB> <targetDB> <outDB> [opts]`

**Options:**

`-s [float] Sensitivity in the range [1:9] (default=4).`

Adjusts the sensitivity of the prefiltering and influences the
prefiltering run time. For detailed explanation see section
[Computation of Prefiltering Scores using mmseqs prefilter](#computation-of-prefiltering-scores-using-mmseqs-prefilter).

`-k [int] k-mer size in the range [6:7] (default=6).`

The size of k-mers used in the prefiltering. For guidelines for
choosing a different k as the default, see section
[Computation of Prefiltering Scores using mmseqs prefilter](#computation-of-prefiltering-scores-using-mmseqs-prefilter).

`–k-score [int] Set the K-mer threshold for the K-mer generation.`

`--alph-size [int] Amino acid alphabet size (default=21).`

Amino acid alphabet size, default = 21 (full amino acid alphabet). For
using a reduced amino acid alphabet, choose a lower value. Reduced amino
acid alphabets reduce the memory usage, but also the sensitivity.

`--max-seq-len [int] Maximum sequence length (default=32000).`

The length of the longest sequence in the database.

`–profile HMM Profile input.`

`--z-score [float] Z-score threshold (default: 50.0).`

Prefiltering Z-score cutoff. A lower z-score cutoff yields more results,
since also less significant results are written to the output. For
detailed explanation see section [Computation of Prefiltering Scores using mmseqs prefilter](#computation-of-prefiltering-scores-using-mmseqs-prefilter).

`--max-seqs [int] Maximum result sequences per query (default=300).`

Maximum number of sequences passing the prefiltering per query. If the
prefiltering result list exceeds the `--max-seqs` value, only the
sequences with the best Z-score pass the prefiltering.

`–search-mode [int] Search mode. Global: 0 Local: 1 Local fast: 2.`

`--no-comp-bias-corr Switch off local amino acid composition bias correction.`

Compositional bias correction assigns lower scores to amino acid matches
of the amino acids that are frequent in their neighborhood in the query
sequence.

`--max-chunk-size [int] Splits target databases in chunks when the database size exceeds the given size. (For memory saving only)`

Maximum number of sequences stored in the index table at some point of
time, default = `INT_MAX`. Restraining the number of sequences stored
reduces the memory usage, but slows down the calculation.

`–fast-mode Fast search is using Z-score instead of logP-Value and extracts hits with a score higher than 6`

`–spaced-kmer-mode Spaced k-mer mode (use consecutive pattern). Disable: 0, Enable: 1`

`--sub-mat [file] Amino acid substitution matrix file.`

Substitution matrices for different sequence diversities in the required
format can be found in the MMseqs2 `data` folder.

`-v [int] Verbosity level: 0=NOTHING, 1=ERROR, 2=WARNING, 3=INFO (default=3).`

Verbosity level in the range [0:3]. With verbosity 0, there is no
terminal output.
`–threads [int] Number of cores used for the computation (default=all cores).`

### Alignment

Calculates Smith-Waterman alignment scores between all sequences in the
query database and the sequences of the target database which passed the
prefiltering.

**Usage:**

`mmseqs align <queryDB> <targetDB> <prefResultsDB> <outDB> [opts]`

**Options:**

`-e [float] Maximum e-value (default=0.01).`

E-value of the local alignment is calculated using Karlin-Altschul
statistics.

`-c [float] Minimum alignment coverage (default=0.8).`

Minimum alignment coverage of both query and database sequence, default
= 0.8. With the value of 0.0, the alignments are assessed using only
the e-value criterion.

`–min-seq-id Minimum sequence identity of sequences`

`--max-seq-len [int] Maximum sequence length (default=32000).`

The length of the longest sequence in the database.

`--max-seqs [int] Maximum alignment results per query sequence (default=300).`

Maximum number of sequences passing the alignment per query. Sequences
are read in the order of the prefiltering lists. The reading for a query
is stopped if the number of sequences for a query sequence exceeds the
`--max-seqs` value.

`--max-rejected [int] Maximum rejected alignments before alignment calculation for a query is aborted. (default=INT_MAX)`

Maximum number of rejected alignments for a query until the alignment
calculation is stopped. A rejected alignment is an alignment that does
not satisfy the e-value and alignment coverage thresholds. Default =
`INT_MAX` (i.e., all alignments are calculated).

`–profile HMM Profile input.`

`--sub-mat [file] Amino acid substitution matrix file.`

Substitution matrices for different sequence diversities in the required
format can be found in the MMseqs2 `data` folder.

`–threads [int] Number of cores used for the computation (default=all cores).`

`-v [int] Verbosity level: 0=NOTHING, 1=ERROR, 2=WARNING, 3=INFO (default=3).`

Verbosity level in the range [0:3]. With verbosity 0, there is no
terminal output.

### Clustering

Calculates a clustering of a sequence database based on Smith Waterman
alignment scores of the sequence pairs.

**Usage:**

`mmseqs clust <sequenceDB> <alnResultsDB> <outDB> [opts]`

**Options:**

`–cluster-mode 0 Setcover, 1 connected component, 2 Greedy clustering by sequence length).`

For the description of the three algorithms, see section [Clustering sequence database using mmseqs cluster](#clustering-sequence-database-using-mmseqs-cluster).

`–min-seq-id [float] Minimum sequence identity of sequences in a cluster (default = 0.0)`

Minimum sequence identity of the cluster members and the representative
sequence. Per default, the sequence identity criterion is switched off.

`--max-seqs [int] Maximum result sequences per query (default=100)`

Maximum alignment results read per query. This is at the same time the
maximum possible number of sequences in the cluster.

`-v [int] Verbosity level: 0=NOTHING, 1=ERROR, 2=WARNING, 3=INFO (default=3).`

Verbosity level in the range [0:3]. With verbosity 0, there is no
terminal output.

Developers Guide
-------------
### Regression test

To run a search regression test execute the following steps: 
    
    # download the runner script and set permissions 
    $ wget https://bitbucket.org/martin_steinegger/mmseqs-benchmark/raw/master/scripts/run_codeship_pipeline.sh
    $ chmod +x run_codeship_pipeline.sh

    # change three varialbes in this file edit the following variables:
    # If you dont have AVX2 on the machine just comment all lines containing MMSEQSAVX

`BASE_DIR="$HOME/clone/regression_test”`
`MMSEQSSSE="$HOME/clone/build/src/mmseqs”`
`MMSEQSAVX="$HOME/clone/build_avx2/src/mmseqs"`

    # run script and set CI_COMMIT_ID to some non-empty string (in our CI system this is automatically set to the git commit).
    $ CI_COMMIT_ID="TESTING" ./run_codeship_pipeline.sh

    # The script will return an error code != 0 if there is a regression in sensitivity of MMseqs2. The error code can be checked with "echo $?".  
    $ [ $? -eq 1 ] && echo "Error"

It will print a report with sensitivity AUCs it achieved and then error out if it did not achieve the minimum AUCs. Currently 0.235 for normal sequence searches and 0.331 for profile searches.

### Sanitizers

MMseqs2 can be built with [ASan](https://github.com/google/sanitizers/wiki/AddressSanitizer)/[MSan](https://github.com/google/sanitizers/wiki/MemorySanitizer)/[UBSan](https://clang.llvm.org/docs/UndefinedBehaviorSanitizer.html)/[TSan](https://clang.llvm.org/docs/ThreadSanitizer.html) support by specifying calling:

```
cmake -DHAVE_SANITIZER=1 -DCMAKE_BUILD_TYPE=ASan ...
```

Replace ASan with MSan, UBsan or TSan for the other sanitizers. CMake will error and abort if your compiler does not support the respective sanitizer.


License Terms
-------------
The software is made available under the terms of the GNU General Public License v3.0. Its contributors assume no responsibility for errors or omissions in the software.
