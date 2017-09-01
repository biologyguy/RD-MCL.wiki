# Curating putative orthogroups with RD-MCL
In the following tutorial, we will perform an end-to-end walkthrough of a workflow that can ultimately leave you with high quality orthogroup assignments for a gene family.

### Table of Contents
- [Setup](#setup)
- [Preamble](#preamble)
- [Step 1](#step-1-acquiring-human-protein-sequences-from-refseq): Acquiring human protein sequences from RefSeq
- [Step 2](#step-2-blast-search-refseq-for-casc-domains): BLAST search RefSeq for CASc domains
- [Step 3](#step-3-filter-blast-hits): Filter BLAST hits
- [Step 4](#step-4-select-sequences-for-rd-mcl): Select sequences for RD-MCL
- [Step 5](#step-5-run-rd-mcl): Run RD-MCL
- [Step 6](#step-6-visualize-rd-mcl-results): Visualize RD-MCL results
- [Step 7](#step-7-assign-orthogroup-names): Assign orthogroup names
- [Step 8](#step-8-assign-the-sequences-not-included-in-rd-mcl-to-the-correct-orthogroups): Assign the sequences not included in RD-MCL to the correct orthogroups

### Setup
Before we get started, you will need to ensure that:

1. You are working on a *NIX system (most likely Linux or Mac OS X)
1. You can launch a bash shell and have at least a rudimentary understanding of how to navigate within that shell 
    * (if this is an issue, start by working through this [excellent tutorial provided by the Software Carpentry Foundation](https://swcarpentry.github.io/shell-novice/))
1. [Python3 and RD-MCL](Installation-Guide) are installed
1. [BuddySuite](https://github.com/biologyguy/BuddySuite/wiki/Installation-Guide) is installed
1. The alignment program [Clustal Omega](http://www.clustal.org/omega/) is installed 
1. You have an active internet connection on the machine you will be using to follow along with the tutorial
1. Having a GUI text editor that you are familiar with is optional, but recommended

### Preamble
We are going to use the [caspases](https://en.wikipedia.org/wiki/Caspase) as our example protein family for this tutorial, because it is widely distributed across the Metazoa, there is significant diversity among the individual proteins, the family as a whole has already enjoyed considerable attention and annotation, and the presence of a CASc domain can be used as the minimum requirement to classify a protein as a caspase. This final point is particularly important, because it constitutes the *human imposed definition* of the family. **Whichever family you choose to study on your own, be very clear about this definition up front!**

Why? Consider that genomic plasticity is a fact of life, leading to all manner of complications when we try to reconstruct the lineage of specific genomic regions. Indels are rampant over evolutionary time, as is wholesale domain swapping, so it is rare for any two genes to be homologous along their entire length. Therefore, contemporary genetic nomenclature is largely a convenience that we use to help us understand patterns and function, not a rigorous means of documenting precise homology and decent.

For example, consider the domain architecture of the mammalian caspases below.

<p align="center"><img src="https://openi.nlm.nih.gov/imgs/512/356/3347503/PMC3347503_AN20758251-01-080-g003.png"></p>

<p align="center"><a href="https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3347503/">Lavrik and Krammer, <i>Acta Naturae.</i> <b>2009</b> Apr; 1(1): 80–83</a></p>

They all contain large and small catalytic domains, which presumably share homologous residues across most of their lengths, but the N-termini of each protein has some combination of DEDs and CARDs (or nothing at all). Therefore, the proteins in this 'family' are fusions of several disparate domains, and the community has decided that the catalytically active domains are the most pertinent for naming purposes. But what if the first people to study caspases were only interested in its protein binding properties? What if they decided that CARD domains were the most important feature? There are dozens of other [CARD containing proteins](https://en.wikipedia.org/wiki/CARD_domain#List_of_CARD_containing_proteins), so one may argue that the naming convention we currently have is simply a quirk of history.

The takeaway message is to not get too hung up on a protein or gene's name, but instead to ask yourself what it is about a particular class of protein that you find the most interesting. What defining features are homologous across all (or most) of the 'family' you want to study? Once you have answered that question, you are all set to sub-classify them into useful orthogroups.

### Step 1: Acquiring an initial caspase sequence from RefSeq

We will begin by searching the well-curated [RefSeq database](https://www.ncbi.nlm.nih.gov/refseq/) for the human caspase-1 sequence using DatabaseBuddy (part of [BuddySuite](https://github.com/biologyguy/BuddySuite)).

Launch DatabaseBuddy and follow along (hopefully the DatabaseBuddy commands will be intuitive, but if you're feeling lost there's a [BuddySuite tutorial](https://github.com/biologyguy/BuddySuite/wiki/Tutorial) that you may want to go through before continuing):

```bash
$: databasebuddy

DbBuddy> database ncbi_prot

DbBuddy> search "(Homo sapiens[Organism]) AND (caspase-1*[Protein Name]) AND (srcdb_refseq[PROP])"

DbBuddy> show
```

If all has gone well, you should see similar output as shown below after running the `show` command:

[<img src="https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/db_hsap_casps.png" />](https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/db_hsap_casps.png)

You'll notice that our search has pulled in a few more sequences than we wanted, but NP_150634 (highlighted) looks like the record we are after, so 'keep' that one and fetch the sequence as a GenBank file.

```bash
DbBuddy> keep "NP_150634.1"

DbBuddy> fetch

DbBuddy> format genbank

DbBuddy> write hsap_casp1.gb

DbBuddy> quit
```

### Step 2: PSI-BLAST search RefSeq for CASc domains
We are starting with the human caspase-1 sequence because it is well curated. As stated in the [preamble](Tutorial#preamble), the catalytic CASc domain is the common feature we will use to designate a sequence as belonging to the family we are currently sub-classifying, so let's use [SeqBuddy](https://github.com/biologyguy/BuddySuite/wiki/SeqBuddy) to pull that specific region out of the sequence we just downloaded and push it into a FASTA file.

```bash
$: seqbuddy hsap_casp1.gb --extract_feature_sequences CASc --out_format fasta > hsap_casp1_casc.fa

```

We now want to use PSI-BLAST to query the RefSeq database for any other sequences containing CASc domains. Navigate to the [NCBI BLASTP web portal](https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Web&PAGE=Proteins&PROGRAM=blastp&RUN_PSIBLAST=on) and run your search after changing the default parameters as marked with red arrows below:

[<img src="https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/blastp.png" />](https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/blastp.png)

You should get back over 3000 results from the first search, but we then want to iterate the PSI-BLAST a few times to pull out as many as possible. Click the "Go" button to do so:

[<img src="https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/psiblast_iterate.png" />](https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/psiblast_iterate.png)

After the fifth iteration, only 5 new records were identified, so we'll call it quits at that point. Complete records can be download from the BLAST results page but it's easier to do our downstream filtering in DatabaseBuddy, so download the CSV hit-table instead:

[<img src="https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/blastp_result.png" />](https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/blastp_result.png)

Rename the file to something a little more meaningful.

```bash
$: mv /path/to/Downloads/<name of your file> ./casc_blast.csv
```

### Step 3: Filter BLAST hits
We can now pull out the uniq accession numbers from all of our hits using UNIX commands and a regular expression:

```bash
$: cut -f2 -d "," casc_blast.csv | \
awk 'match($0,"[NX]P_[0-9]+(.[0-9]+)?") {print substr($0,RSTART,RLENGTH)}' | \
sort | uniq > casc_blast_accns.txt
```

Finally, load the accessions up into DatabaseBuddy to get a better look at what was returned.

```
$: databasebuddy casc_blast_accns.txt

DbBuddy> sort organism

DbBuddy> show 100
```

[<img src="https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/db_refseq_res.png" />](https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/db_refseq_res.png)

Many of the records are alternate splice variants/isoforms. Although this is useful information in many contexts, splice variants are not homologs (they are the same gene!), so they need to be filtered down to a representative transcript. Let's remove everything except the primary variants, and also get rid of anything marked as partial or LOW QUALITY.

```bash
DbBuddy> remove "[iI]soform (X1[0-9]|X[2-9])" "[iI]soform (1[0-9]|[2-9])" "[iI]soform [b-zB-Z]"

DbBuddy> remove "LOW QUALITY PROTEIN" "partial"

```

This leaves just under 3,000 sequences.

[<img src="https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/db_filter1.png" />](https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/images/db_filter1.png)

Once again, fetch the records and save them in GenBank format:

```bash
DbBuddy> fetch

DbBuddy> format genbank

DbBuddy> write refseq_casps.gb

DbBuddy> quit

```

### Step 4: Select sequences for RD-MCL
When you installed RD-MCL, it came pre-packaged with another program called `split_gb_by_taxa`. Use it now to visualize the taxonomic distribution of the records you just curated:

```bash
$: split_gb_by_taxa refseq_casps.gb -l 3

Eukaryota    2967
 |Cryptophyta    1
 | |Pyrenomonadales    1
 | | |Geminigeraceae    1
 |Metazoa    2966
 | |Echinodermata    42
 | | |Eleutherozoa    42
 | |Porifera    32
 | | |Demospongiae    32
 | |Platyhelminthes    8
 | | |Trematoda    8
 | |Hemichordata    16
 | | |Enteropneusta    16
 | |Placozoa    1
 | | |Trichoplax    1
 | |Cnidaria    86
 | | |Anthozoa    64
 | | |Hydrozoa    22
 | |Chordata    2008
 | | |Craniata    1947
 | | |Cephalochordata    46
 | | |Tunicata    15
 | |Ecdysozoa    625
 | | |Scalidophora    4
 | | |Nematoda    17
 | | |Arthropoda    604
 | |Lophotrochozoa    148
 | | |Annelida    6
 | | |Brachiopoda    47
 | | |Mollusca    95
```




### Step 5: Run RD-MCL


### Step 6: Visualize RD-MCL results


### Step 7: Assign orthogroup names


### Step 8: Assign the sequences not included in RD-MCL to the correct orthogroups



[//]: # (A tree with the CASc domain may place two genes very closely together, but their other domains would push them far apart.) RID-T92YEB5F014

TBVDYKHG014