# Curating putative orthogroups with RD-MCL
In the following tutorial, we will perform an end-to-end walkthrough of a workflow that can ultimately leave you with high quality orthogroup assignments for a gene family.

### Setup
Before we get started, you will need to ensure that:

1) You are working on a *NIX system (most likely Linux or Mac OS X)
1) [Python3 and RD-MCL](Installation-Guide) are installed
1) [BuddySuite](https://github.com/biologyguy/BuddySuite/wiki/Installation-Guide) is installed
1) An alignment program like [MAFFT](http://mafft.cbrc.jp/alignment/software/) or [Clustal Omega](http://www.clustal.org/omega/) is installed
1) You have an active internet connection on the machine you will be using to follow along with the tutorial
1) Having a GUI text editor that you are familiar with is optional, but recommended

### Preamble
We are going to use the [caspases](https://en.wikipedia.org/wiki/Caspase) as our example protein family for this tutorial, because it is widely distributed across the Metazoa, there is significant diversity among the individual proteins, the family as a whole has already enjoyed considerable attention and annotation, and the presence of a CASc domain can be used as the minimum requirement to classify a protein as a caspase. This final point is particularly important, because it constitutes the *human imposed definition* of the family. **Whichever family you choose to study on your own, be very clear about this definition up front!**

Why? Consider that genomic plasticity is a fact of life, leading to all manner of complications when we try to reconstruct the lineage of specific genomic regions. Indels are rampant over evolutionary time, as is wholesale domain swapping, so it is rare for any two genes to be homologous along their entire length. Therefore, contemporary genetic nomenclature is a largely a convenience that we use to help us understand patterns and function, not a rigorous means of documenting precise homology and decent.

For example, consider the domain architecture of the mammalian caspases below.

<p align="center"><img src="https://openi.nlm.nih.gov/imgs/512/356/3347503/PMC3347503_AN20758251-01-080-g003.png"></p>

<p align="center"><a href="https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3347503/">Lavrik and Krammer, <i>Acta Naturae.</i> <b>2009</b> Apr; 1(1): 80–83</a></p>

They all contain large and small catalytic domains, which presumably share homologous residues across most of their lengths, but the N-termini of each protein has some combination of DEDs and CARDs (or nothing at all). Therefore, the the proteins in this 'family' are fusions of several disparate domains, and the community has decided that the catalytically active domains are the most pertinent for naming purposes. But what if the first people to study caspases were only interested in its protein binding properties? What if they decided that CARD domains were the most important feature? There are dozens of other [CARD containing proteins](https://en.wikipedia.org/wiki/CARD_domain#List_of_CARD_containing_proteins), so one may argue that the naming convention we currently have is simply a quirk of history.

The takeaway message is to not get too hung up on a protein or gene's name, but instead to ask yourself what it is about a particular class of protein that you find the most interesting. What defining features are homologous across all (or most) of the 'family' you want to study? Once you have answered that question, you are all set to sub-classify them into useful orthogroups.

### Step 1: Acquiring human protein sequences from RefSeq
We will begin by searching the well-curated [RefSeq database](https://www.ncbi.nlm.nih.gov/refseq/) for human caspase sequences using DatabaseBuddy (part of [BuddySuite](https://github.com/biologyguy/BuddySuite)).

Launch DatabaseBuddy and follow along:

```bash
$: databasebuddy

DbBuddy> database ncbi_prot

DbBuddy> search (Homo sapiens[Organism]) AND caspase*[Protein Name]

DbBuddy> keep "NP_" "caspase-"

DbBuddy> remove "[iI]soform [b-zB-Z2-9]"

DbBuddy> sort comments

DbBuddy> show
```

Hopefully the DatabaseBuddy commands are intuitive, but if you're feeling lost there is a [BuddySuite tutorial](https://github.com/biologyguy/BuddySuite/wiki/Tutorial) that you may want to go through before continuing. If all has gone well, you should see similar output as shown below after running the `show` command:

[<img src="https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/db_hsap_casps.png" />](https://raw.githubusercontent.com/biologyguy/RD-MCL/master/tutorial/db_hsap_casps.png)

You'll notice that there are a few duplicate sequences. Let's just remove them manually and then fetch the actual sequences as a GenBank file.

```bash
DbBuddy> remove 'NP_001244047.1' 'NP_116786.1' 'NP_001253985.1' 'NP_203125.1'

DbBuddy> fetch

DbBuddy> format genbank

DbBuddy> write hsap_casps.gb

DbBuddy> quit
```

We are starting with the human sequences because they are well curated. As stated in the [preamble](Tutorial#Preamble), the catalytic CASc domain is the common feature we will use to designate a sequence as belonging to the family we are currently sub-classifying, so let's us [SeqBuddy](https://github.com/biologyguy/BuddySuite/wiki/SeqBuddy) to pull those specific regions out of the sequences we just downloaded and push them into a FASTA file.

```bash
$: seqbuddy hsap_casps.gb --extract_feature_sequences --out_format fasta > hsap_casps.fa

```


[//]: # (A tree with the CASc domain may place two genes very closely together, but their other domains would push them far apart.)