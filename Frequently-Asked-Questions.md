## How to search nucleotides against a protein database

To search with nucleotide sequences against a protein database the
following protocol can be used.

    mmseqs createdb nucl.fasta nucldb
    mmseqs extractorf nucldb nucldb_orf --longest-orf --min-length 30 --max-length 48000
    mmseqs translatenucleotide  nucldb_orf nucldb_orf_aa
    mmseqs search nucldb_orf_aa targetDB resultDB tmp 

First you convert your DNA fasta file to a mmseqs database with
`createdb`. All open reading frames (ORFs) from each six frame can be
extraced by using `extractorf`. This ORFs can be converted into proteins
by `translatenucleotide`.

## How to extract representative sequence from clustering

To extract the representative of a clustering the following commands can
be used.

    mmseqs result2msa sequenceDB sequenceDB clu clu_rep --only-rep-seq
    mmseqs result2flat sequenceDB sequenceDB clu_rep clu_rep.fasta

## How to redundancy filter sequences with identical length and 100% length overlap.

To redundancy filter sequences of identical length and 100% overlap
`mmseqs clusthash` can be used. It reduces each sequence to a
five-letter alphabet, computes a 64 bit CRC32 hash value for the
full-length sequences, and places sequences with identical hash code
that satisfy the sequence identity threshold into the same cluster.

Example: cluster sequences at 90% sequence identity

    mmseqs clusterhash sequenceDB resultDB --min-seq-id 0.9
    mmseqs cluster sequenceDB resultDB clusterDB

### How to add sequence identities and other alignment information to a clustering result.

We can add sequence identities and other alignment information to the
clustering result `outDB` by running an additional align step:

    $ mmseqs align sequenceDB sequenceDB resultDB alignDB -a
    $ mmseqs createtsv sequenceDB sequenceDB alignDB align.tsv 

The `-a` parameter computes the whole backtrace. `--alignment-mode 3`
could be used instead if the backtrace is not needed. This would save
disk space. The backtrace is however computed anyway (for the
calculation of the sequence identities) and then discarded.