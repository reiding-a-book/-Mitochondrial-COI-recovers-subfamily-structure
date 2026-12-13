# Mitochondrial COI recovers subfamily structure but not every species boundary in suckermouth armored catfishes (*Loricariidae*)

**Organism:** 31 species of *Loricariidae* (*Siluriformes*), 29 ingroup and 2 outgroup.
**Hypothesis:** COI barcode relationships mirror the observable (morphological) differentiation that defines loricariid genera and subfamilies.
**Conclusion:** COI tracks subfamily and most genus groupings. It fails where species are young or hybridise (*Pterygoplichthys*, *Harttiella*), where vouchers are misidentified, and at the deepest node (*Delturinae*).

## I. Introduction

*Loricariidae*, the suckermouth armored catfishes, is the most species-rich catfish family, with roughly 1,050 species (Lujan et al. 2015; Roxo et al. 2019). Their morphological diversity has long made them a model of Neotropical speciation. Recent molecular studies have redrawn subfamily limits: they erected *Delturinae* (Reis et al. 2006), split the old *Hypoptopomatinae* into three subfamilies (Chiachio et al. 2008; Roxo et al. 2014), and reorganised *Loricariinae* into tribes (Covain et al. 2016; Londoño-Burbano & Reis 2021). The mitochondrial COI barcode separates most fish species (Hebert et al. 2003; Ward et al. 2005), and thousands of loricariid barcodes are public, but few studies test how well COI relationships match visible morphological differences. Sailfin plecos (*Pterygoplichthys pardalis* and *P. disjunctivus*), for example, cannot be told apart by COI (Bijukumar et al. 2015). This study builds a reproducible GenBank-to-tree pipeline for 29 loricariids from *Hypostominae*, *Loricariinae* and the *Hypoptopomatinae* group. It asks where COI relationships agree with observable differentiation and where they do not. *Loricariidae* suits this question because closely related species hybridize, and because wild collection is difficult while the aquarium trade is extensive, so some public sequences come from traded, possibly misidentified, specimens.

## II. Methods

The whole analysis runs from one primary script, [`run_all.sh`](run_all.sh). It reads the two input workbooks in `Gene_data/Base/` (`targets_Loricariidae.xlsx` and `outgroup.xlsx`) and writes its Python helper scripts. It then retrieves, filters, aligns and analyses the data, writes the results back into the workbooks, and copies everything to `Gene_data/` (Fig. 1). It was run under WSL (Ubuntu) on Windows 11 in the conda based environment.

![Workflow of run_all.sh](misc/Fig1_pipeline.png)

**Figure 1** Workflow of `run_all.sh`, from the input workbooks (`targets_Loricariidae.xlsx`, `outgroup.xlsx`) to the tree and distance tables. Asked Claude to visualize path to save word space.

**Code 1** Commands used to run `run_all.sh` in this study

```bash
cd ~/tree
cp /mnt/c/Users/reidj/Downloads/run_all.sh ~/tree/
sed -i 's/\r$//' run_all.sh     
chmod +x run_all.sh
./run_all.sh
```

**Code 2** Commands to reproduce the analysis. Download the full repository (.zip) first, then replace the paths in `< >` with your own. Inside `run_all.sh`, also set `download_folder` to the folder that holds `Gene_data`, and `personal_email` to your own address. Do this as well inside of the run_all.sh file.

```bash
cd ~/<working_folder>
cp /mnt/c/Users/<your_user>/<download_folder>/run_all.sh ~/<working_folder>/
sed -i 's/\r$//' run_all.sh
chmod +x run_all.sh
./run_all.sh
```

**Table 1** Software used

| Step                      | Software                                                                    | Version               | Key parameters                                                                                                                  |
| ------------------------- | --------------------------------------------------------------------------- | --------------------- | ------------------------------------------------------------------------------------------------------------------------------- |
| Sequence retrieval        | NCBI E-utilities via Python `urllib` + openpyxl (`fetch_sequences.py`)      | Python 3 (conda base) | `--targets` `targets_Loricariidae.xlsx` / `outgroup.xlsx`, `--marker COI`, `--tier genome` (in-group), `--tier all` (out-group) |
| Length filter             | `filter_fasta.py`                                                           | —                     | 400–900 bp                                                                                                                      |
| Alignment                 | MAFFT (Katoh & Standley 2013)                                               | v7.526                | `--auto` (MAFFT selects the alignment strategy)                                                                                 |
| Model selection + ML tree | IQ-TREE 3 (Wong et al. 2026) with ModelFinder (Kalyaanamoorthy et al. 2017) | 3.1.4                 | BIC, `-B 1000`, `-o Rhinelepis_aspera`, random seed (785704 in this run)                                                        |
| Branch support            | UFBoot2 (Hoang et al. 2018)                                                 | in IQ-TREE 3.1.4      | 1,000 replicates                                                                                                                |
| Distance tables           | `relationships.py`, `pdistance_stats.py` (openpyxl)                         | —                     | ML and uncorrected *p*-distances                                                                                                |
| Tree drawing              | FigTree (Rambaut 2018)                                                      | 1.4.4                 | See step 7                                                                                                                      |
| Alignment inspection      | AliView (Larsson 2014)                                                      | 1.33                  | See step 5                                                                                                                      
| Instruction               | Typedown                                                                    | 0.2.1                 |

### 1. Input data and taxon sampling

The input data are two Excel workbooks in `Gene_data/Base/`:

- **`targets_Loricariidae.xlsx`**: the in-group list of 29 species.
- **`outgroup.xlsx`**: the out-group, two *Rhinelepinae* species (*Rhinelepis aspera* and *Pseudorinelepis genibarbis*), used to root the tree.

Each workbook lists one species per row with the columns `species`, `genus`, `subfamily` and `sequencing_category`. `run_all.sh` reads both workbooks directly from that folder (path set by `INPUT_DIR` at the top of the script) and copies them to `~/tree/input/` before anything else runs. After retrieval, `Analysis/enrich_base.py` writes the results back into the same workbooks. It adds the columns `accession`, `length_bp`, `ncbi_title`, `source_url`, `retrieved_utc` and `status`, so each workbook also records where every sequence came from.

### 2. Sequence retrieval (NCBI GenBank)

`analysis/fetch_sequences.py` reads the species from the workbook (**openpyxl**) and, for each one, runs NCBI **esearch** on **nuccore** with this query:

```bash
"<species>"[Organism] AND ("COI"[Gene] OR "COX1"[Gene] OR "cytochrome c oxidase subunit I"[Title]) NOT UNVERIFIED[Keyword]
```

It keeps up to 25 hits and gets their lengths with **esummary**. Among hits of 400–2,500 bp, it picks the one closest to the standard 655-bp barcode. It then downloads that record with **efetch** (FASTA) and renames it `>Genus_species|Accession`. A provenance file, `sources_*.xlsx`, records each choice: accession, length, number of candidates, NCBI title, URL and UTC retrieval time. Requests were spaced 0.34 s apart, following NCBI policy without an API key. NCBI also requires a contact email with each request. The personal address used is replaced by `<email>` below. All 31 species returned a sequence (519–696 bp, median 652).

```bash
python fetch_sequences.py --email <email> --tier genome --marker COI \
  --targets input/targets_Loricariidae.xlsx --out-fasta ingroup.fasta --out-sources sources_ingroup.xlsx
python fetch_sequences.py --email <email> --tier all --marker COI \
  --targets input/outgroup.xlsx --out-fasta outgroup.fasta --out-sources sources_outgroup.xlsx
cat ingroup.fasta outgroup.fasta > all_raw.fasta
```

### 3. Length filtering

```bash
python filter_fasta.py all_raw.fasta sequences_Loricariidae.fasta 400 900
```

This step removes partial fragments and mitogenome-length records. All 31 sequences passed. Any sequences that had failed in previous run were removed and run was attempted till all sequences passed.

### 4. Multiple sequence alignment

```bash
mafft --auto --quiet sequences_Loricariidae.fasta > aligned_Loricariidae.fasta
```

### 5. Alignment inspection (AliView)

`aligned_Loricariidae.fasta` was opened in AliView and checked by eye for misaligned ends and gap placement. It was also translated with the vertebrate mitochondrial code (*Translate → Genetic code 2*) to confirm the reading frame. A script check confirmed that no sequence contains an internal stop codon. Alignment statistics come from IQ-TREE (Results). Uncorrected pairwise *p*-distances (pairwise deletion of gaps and ambiguities) were calculated with [`pdistance_stats.py`](analysis/pdistance_stats.py) and written to [`misc/pdistance_matrix.xlsx`](misc/pdistance_matrix.xlsx).

```bash
python code/pdistance_stats.py        # p-distances, group means, stop-codon check
```

### 6. Model selection and maximum-likelihood tree (IQ-TREE 3)

```bash
iqtree3 -s aligned_Loricariidae.fasta -B 1000 -o "Rhinelepis_aspera|HM376400.1" \
        -nt AUTO --prefix Loricariidae_ML -redo -quiet
```

ModelFinder tested models under the **Bayesian Information Criterion (BIC)**. Support comes from <u>1,000</u> ultrafast bootstrap replicates. Output: `Loricariidae_ML.treefile` (ML tree with UFBoot labels), **.contree**, **.iqtree** (report), **.mldist** (ML distances) and **.log**. IQ-TREE chose the number of threads automatically. The random seed for the reported run was 785704. Rerunning gives a new seed, so likelihoods and support values may differ marginally between runs.

### 7. Tree visualisation (FigTree)

`Loricariidae_ML.treefile` was opened in FigTree 1.4.4 and drawn as follows:

- rooted on *Rhinelepis aspera* and *Pseudorinelepis genibarbis* 
- ordered by increasing node size 
- node labels set to label to show UFBoot support
- tips coloured by subfamily
- a scale bar added
- exported with as PNG
  
  

### 8. Genetic relationship tables

Coloration visualizes genetic relationship however does not translate well onto md file, utilized claude to visualize data.

- open `pdistance_matrix.xlsx` and select the numbers

- go to home -> conditional formatting -> color scales and pick a two or tree color scale
  
  

### 9. Morphological Analysis

Morphological data for each species were compiled from FishBase (Froese & Pauly 2026) and the original descriptions/taxonomical revision cited there. (Pereira et al. 2003; Aquino & Schaefer 2010; Weber et al. 2012; Covain et al. 2012; Armbruster et al. 2015; Ray & Armbuster 2016). For each species the following was recorded: Authority, max length (SL or TL depending on publisher), native range/habitat, and the diagnostic characters used to identify. These characteristics include adipose fin presence or absence, the number of dorsal fin rays, snout tentacles caudal peduncle shape and proportions, odontode development, and coloration/pattern formation. Photos of each species were used to confirm these measurements to best ability. 

Each species' traits were then compared with its position in the ML tree and its nearest relatives by unmeasured p-distance.  

Species were scored on the following criteria:

- Yes: The sister lineages share the species diagnostic traits or genus/subfamily characteristics (UFBoot ≥) 70 

- Partly: Agree at a subfamily level but not at a genus level or support is week (< 70)

- No: COI groups the species with taxa that differ in diagnostic traits, or fait to seperate the species that differ visibly.

## III. Results and discussion

**Table 2** In-group species, GenBank accessions and current classification. All sequences are partial COI CDS. Accessions link to NCBI.

| #   | Species                         | Workbook subfamily | Current placement                  | Accession                                                     | Length (bp) | Voucher / isolate | GenBank record name                      |
| --- | ------------------------------- | ------------------ | ---------------------------------- | ------------------------------------------------------------- | ----------- | ----------------- | ---------------------------------------- |
| 1   | *Hemipsilichthys nimius*        | *Delturinae*       | *Delturinae*                       | [MG825032.1](https://www.ncbi.nlm.nih.gov/nuccore/MG825032.1) | 658         | MNLM5168          |                                          |
| 2   | *Hypoptopoma incognitum*        | *Hypoptopomatinae* | *Hypoptopomatinae*                 | [KP772573.1](https://www.ncbi.nlm.nih.gov/nuccore/KP772573.1) | 594         | INPA 43865        |                                          |
| 3   | *Otocinclus affinis*            | *Hypoptopomatinae* | *Hypoptopomatinae*                 | [EU359431.1](https://www.ncbi.nlm.nih.gov/nuccore/EU359431.1) | 696         |                   |                                          |
| 4   | *Otocinclus hoppei*             | *Hypoptopomatinae* | *Hypoptopomatinae*                 | [KM104504.1](https://www.ncbi.nlm.nih.gov/nuccore/KM104504.1) | 534         | MHNG2613.057 CA25 |                                          |
| 5   | *Kronichthys heylandi*          | *Hypoptopomatinae* | *Neoplecostominae*                 | [MW150965.1](https://www.ncbi.nlm.nih.gov/nuccore/MW150965.1) | 519         | LBP14341 54701    |                                          |
| 6   | *Neoplecostomus microps*        | *Hypoptopomatinae* | *Neoplecostominae*                 | [EU359429.1](https://www.ncbi.nlm.nih.gov/nuccore/EU359429.1) | 655         |                   |                                          |
| 7   | *Parotocinclus maculicauda*     | *Hypoptopomatinae* | *Otothyrinae*                      | [MG825033.1](https://www.ncbi.nlm.nih.gov/nuccore/MG825033.1) | 658         | MNLM5136          |                                          |
| 8   | *Schizolecis guentheri*         | *Hypoptopomatinae* | *Otothyrinae*                      | [GU702294.1](https://www.ncbi.nlm.nih.gov/nuccore/GU702294.1) | 655         | LBP-37744         | *Schizolecis guntheri*                   |
| 9   | *Ancistomus snethlageae*        | *Hypostominae*     | *Hypostominae* (*Peckoltia* clade) | [MN854628.1](https://www.ncbi.nlm.nih.gov/nuccore/MN854628.1) | 631         | Aqua20_p82        |                                          |
| 10  | *Ancistrus multispinis*         | *Hypostominae*     | *Hypostominae*: *Ancistrini*       | [MG825030.1](https://www.ncbi.nlm.nih.gov/nuccore/MG825030.1) | 656         | MNLM5083          | *Peckoltia multispinis*                  |
| 11  | *Ancistrus temminckii*          | *Hypostominae*     | *Hypostominae*: *Ancistrini*       | [MZ051822.1](https://www.ncbi.nlm.nih.gov/nuccore/MZ051822.1) | 650         | GF06-665          |                                          |
| 12  | *Aphanotorulus emarginatus*     | *Hypostominae*     | *Hypostominae*: *Hypostomini*      | [MN854527.1](https://www.ncbi.nlm.nih.gov/nuccore/MN854527.1) | 691         | BRA008_CBJ        |                                          |
| 13  | *Hypostomus affinis*            | *Hypostominae*     | *Hypostominae*: *Hypostomini*      | [MK355285.1](https://www.ncbi.nlm.nih.gov/nuccore/MK355285.1) | 655         | YTR-65            |                                          |
| 14  | *Hypostomus ancistroides*       | *Hypostominae*     | *Hypostominae*: *Hypostomini*      | [MK464111.1](https://www.ncbi.nlm.nih.gov/nuccore/MK464111.1) | 652         | JCB92             |                                          |
| 15  | *Hypostomus plecostomus*        | *Hypostominae*     | *Hypostominae*: *Hypostomini*      | [JN026851.1](https://www.ncbi.nlm.nih.gov/nuccore/JN026851.1) | 658         | HYPL-Petshop-1    |                                          |
| 16  | *Pterygoplichthys ambrosettii*  | *Hypostominae*     | *Hypostominae*: *Hypostomini*      | [PX916258.1](https://www.ncbi.nlm.nih.gov/nuccore/PX916258.1) | 653         | 9.FISH.F1R1       |                                          |
| 17  | *Pterygoplichthys disjunctivus* | *Hypostominae*     | *Hypostominae*: *Hypostomini*      | [PX916271.1](https://www.ncbi.nlm.nih.gov/nuccore/PX916271.1) | 657         | 25.FISH.F1R1      |                                          |
| 18  | *Pterygoplichthys pardalis*     | *Hypostominae*     | *Hypostominae*: *Hypostomini*      | [QB373729.1](https://www.ncbi.nlm.nih.gov/nuccore/QB373729.1) | 656         | CIFRI.F.PP-3      |                                          |
| 19  | *Harttiella crassicauda*        | *Loricariinae*     | *Loricariinae*: *Harttiini*        | [JF292270.1](https://www.ncbi.nlm.nih.gov/nuccore/JF292270.1) | 594         | MUS 306           |                                          |
| 20  | *Harttiella intermedia*         | *Loricariinae*     | *Loricariinae*: *Harttiini*        | [JF292285.1](https://www.ncbi.nlm.nih.gov/nuccore/JF292285.1) | 594         | MUS 651           | *Harttiella* sp. (pre-description label) |
| 21  | *Harttiella longicauda*         | *Loricariinae*     | *Loricariinae*: *Harttiini*        | [JF292283.1](https://www.ncbi.nlm.nih.gov/nuccore/JF292283.1) | 594         | GF07-111          | *Harttiella* sp. (pre-description label) |
| 22  | *Harttiella lucifer*            | *Loricariinae*     | *Loricariinae*: *Harttiini*        | [MZ051143.1](https://www.ncbi.nlm.nih.gov/nuccore/MZ051143.1) | 638         | MUS 826           |                                          |
| 23  | *Harttiella parva*              | *Loricariinae*     | *Loricariinae*: *Harttiini*        | [JF292276.1](https://www.ncbi.nlm.nih.gov/nuccore/JF292276.1) | 594         | MUS 611           | *Harttiella* sp. (pre-description label) |
| 24  | *Harttiella pilosa*             | *Loricariinae*     | *Loricariinae*: *Harttiini*        | [JF292273.1](https://www.ncbi.nlm.nih.gov/nuccore/JF292273.1) | 594         | GF06-344          | *Harttiella* sp. (pre-description label) |
| 25  | *Loricaria cataphracta*         | *Loricariinae*     | *Loricariinae*: *Loricariini*      | [KP772582.1](https://www.ncbi.nlm.nih.gov/nuccore/KP772582.1) | 627         | INPA 43893        |                                          |
| 26  | *Loricariichthys castaneus*     | *Loricariinae*     | *Loricariinae*: *Loricariini*      | [MG825013.1](https://www.ncbi.nlm.nih.gov/nuccore/MG825013.1) | 658         | MNLM5112          |                                          |
| 27  | *Loricariichthys platymetopon*  | *Loricariinae*     | *Loricariinae*: *Loricariini*      | [GU701638.1](https://www.ncbi.nlm.nih.gov/nuccore/GU701638.1) | 652         | LBP-26393         |                                          |
| 28  | *Rineloricaria lanceolata*      | *Loricariinae*     | *Loricariinae*: *Loricariini*      | [KM104510.1](https://www.ncbi.nlm.nih.gov/nuccore/KM104510.1) | 534         | LBP1557 11505     |                                          |
| 29  | *Sturisomatichthys panamensis*  | *Loricariinae*     | *Loricariinae*: *Farlowellini*     | [MG937276.1](https://www.ncbi.nlm.nih.gov/nuccore/MG937276.1) | 648         | stri-3554         |                                          |

**Table 3** Out-group species (*Rhinelepinae*)

| Species                      | Accession                                                     | Length (bp) | Voucher   | Role      |
| ---------------------------- | ------------------------------------------------------------- | ----------- | --------- | --------- |
| *Rhinelepis aspera*          | [HM376400.1](https://www.ncbi.nlm.nih.gov/nuccore/HM376400.1) | 652         | LBP 26754 | Root      |
| *Pseudorinelepis genibarbis* | [KT952452.1](https://www.ncbi.nlm.nih.gov/nuccore/KT952452.1) | 685         | IIAP 728  | Out-group |

![Fig2_alignment_overview](misc/Fig2_alignment_overview.png)
**Figure 2** MAFFT alignment of 31 COI sequences (709 sites). Taxa are in tree order. Image generated by Claude (AI) to visualize data. **Note**: Aliview does not provide adaquite visual results as shown below. 



![](misc/aligned_Loricariidae.png)**Figure 3** Results from Aliview, visualization does not translate well. 



The alignment has 709 sites. Of these, 435 (61.4%) are constant and 241 are parsimony informative (Fig. 2). ModelFinder chose TPM2u+F+I+G4 (BIC = 12,128.9; 57.4% invariable sites; α = 1.55). Transitions occur roughly seven times as often as transversions.

![](misc/Colored_tree.jpg "Visualized Tree")*

**Figure 4** Maximum-likelihood COI tree (IQ-TREE 3, lnL = −5,847.83). Node labels show UFBoot support; values below 70 are in red. Tips are coloured by current subfamily.

The in-group splits into *Loricariinae* (UFBoot 90) and *Hypostominae* plus the *Hypoptopomatinae* group (70) (Fig. 4). This matches the backbone from ultraconserved elements (Roxo et al. 2019). *Neoplecostominae* (*Kronichthys* + *Neoplecostomus*, 98) is sister to *Otothyrinae* (*Parotocinclus* + *Schizolecis*, 100) (72), as in Chiachio et al. (2008) and Roxo et al. (2014). Every genus with more than one species is monophyletic except *Hypostomus*. Deep nodes within subfamilies are weak (36–69), as expected for a single 650-bp marker.

**Table 4** Uncorrected COI *p*-distances by taxonomic level, excluding the *H. plecostomus* record

| Comparison                      | Pairs | Mean (%) | Range (%) |
| ------------------------------- | ----- | -------- | --------- |
| Congeneric                      | 22    | 5.5      | 0.0–11.1  |
| Same subfamily, different genus | 75    | 14.4     | 6.1–20.7  |
| Different subfamily (in-group)  | 282   | 18.1     | 13.9–24.4 |
| In-group vs. *Rhinelepinae*     | 56    | 18.3     | 15.5–22.1 |

![Fig4_pdistance_heatmap](misc/Fig4_pdistance_heatmap.png)

**Figure 5** Pairwise uncorrected *p*-distances in tree order created by Claude for visualization. both drawn from `Pdistance_matrix.xlsx`

![](misc/heat.png)

**Figure 6.** Pairwise uncorrected p-disrtances in tree order using Excel to analyse. Again, does not translate well. 



Mean distance rises with taxonomic rank (Table 4, Fig. 5/6), so overall COI follows the classification built on morphology. 

The exceptions are informative:

1. ***Harttiella*** reproduces the pattern used to describe the genus. *H. lucifer* is the most divergent species (10.1–10.6%). *H. intermedia* and *H. longicauda* differ by only 0.3%, even though their body proportions separate them. That conflict between morphometrics and genetics is what *intermedia* refers to (Covain et al. 2012). Here, visible differentiation outpaces COI divergence.

2. ***Pterygoplichthys*** ***pardalis***, ***P. disjunctivus*** and ***P. ambrosettii*** are 0.0–0.6% apart. This fits earlier reports that COI does not separate sailfin plecos, possibly due to introgression (Wu et al. 2011; Bijukumar et al. 2015). Their colour-pattern differences are not reflected in COI.

3. **The pet-trade *Hypostomus plecostomus*** (JN026851) is 0.0–0.8% from *Pterygoplichthys* and 6.3–7.1% from other *Hypostomus*. It is most likely a misidentified sailfin pleco, which makes *Hypostomus* look paraphyletic.

4. ***Hemipsilichthys nimius*** (*Delturinae*) is 16–20% from every taxon and falls inside *Loricariinae* with weak support (36). UCE data place *Delturinae* as sister to all other loricariids (Roxo et al. 2019). Rooting on *Rhinelepinae* therefore cannot place it correctly, and its position here is a long-branch artefact.

By comparing the tree with the species descriptions (appendix A), COI groupings matched visible traits in most genera. For example, the fleshy snout tentacles of *ancistrus* & the adipose fin that separates *parotocinclus* from thesimilar *otocinclus*, which faill into different subfamilies (fig. 4). The barcode broke down in both direction within *Harttiella* *H. intermedia* (A20) has the stocky body of the *crassicauda* group but the *longicauda* groups barcode, while *H. Lucifer* (A22) is genetically the most distinct species yet has no unique traits. in *Pterygoplichthys*, *P. pardalis* (A18) and *p.disjunctivus* (A17) colors forms share nearly indentical COI.

## References

1. Aquino AE, Schaefer SA. 2010. Systematics of the genus *Hypoptopoma* Günther, 1868 (*Siluriformes*, *Loricariidae*). *Bulletin of the American Museum of Natural History* 336: 1–110. https://doi.org/10.1206/336.1
2. Armbruster JW. 2008. The genus *Peckoltia* with the description of two new species and a reanalysis of the phylogeny of the genera of the *Hypostominae* (*Siluriformes*: *Loricariidae*). *Zootaxa* 1822: 1–76. https://doi.org/10.11646/zootaxa.1822.1.1
3. Armbruster JW, Werneke DC, Tan M. 2015. Three new species of saddled loricariid catfishes, and a review of *Hemiancistrus*, *Peckoltia*, and allied genera (*Siluriformes*). *ZooKeys* 480: 97–123. https://doi.org/10.3897/zookeys.480.6540
4. Bijukumar A, Smrithy R, Sureshkumar U, George S. 2015. Invasion of South American suckermouth armoured catfishes *Pterygoplichthys* spp. (*Loricariidae*) in Kerala, India – a case study. *Journal of Threatened Taxa* 7(3): 6987–6995. https://doi.org/10.11609/JoTT.o4133.6987-95
5. Chiachio MC, Oliveira C, Montoya-Burgos JI. 2008. Molecular systematic and historical biogeography of the armored Neotropical catfishes *Hypoptopomatinae* and *Neoplecostominae* (*Siluriformes*: *Loricariidae*). *Molecular Phylogenetics and Evolution* 49: 606–617. https://doi.org/10.1016/j.ympev.2008.08.013
6. Covain R, Fisch-Muller S, Montoya-Burgos JI, Mol JH, Le Bail P-Y, Dray S. 2012. The *Harttiini* (*Siluriformes*, *Loricariidae*) from the Guianas: a multi-table approach to assess their diversity, evolution, and distribution. *Cybium* 36(1): 115–161. https://doi.org/10.26028/cybium/2012-361-010
7. Covain R, Fisch-Muller S, Oliveira C, Mol JH, Montoya-Burgos JI, Dray S. 2016. Molecular phylogeny of the highly diversified catfish subfamily *Loricariinae* (*Siluriformes*, *Loricariidae*) reveals incongruences with morphological classification. *Molecular Phylogenetics and Evolution* 94: 492–517. https://doi.org/10.1016/j.ympev.2015.10.018
8. Froese R, Pauly D (eds). 2026. FishBase. World Wide Web electronic publication. https://www.fishbase.org (accessed December 2026).
9. Hebert PDN, Cywinska A, Ball SL, deWaard JR. 2003. Biological identifications through DNA barcodes. *Proceedings of the Royal Society B* 270: 313–321. https://doi.org/10.1098/rspb.2002.2218
10. Hoang DT, Chernomor O, von Haeseler A, Minh BQ, Vinh LS. 2018. UFBoot2: improving the ultrafast bootstrap approximation. *Molecular Biology and Evolution* 35: 518–522. https://doi.org/10.1093/molbev/msx281
11. Kalyaanamoorthy S, Minh BQ, Wong TKF, von Haeseler A, Jermiin LS. 2017. ModelFinder: fast model selection for accurate phylogenetic estimates. *Nature Methods* 14: 587–589. https://doi.org/10.1038/nmeth.4285
12. Katoh K, Standley DM. 2013. MAFFT multiple sequence alignment software version 7: improvements in performance and usability. *Molecular Biology and Evolution* 30: 772–780. https://doi.org/10.1093/molbev/mst010
13. Larsson A. 2014. AliView: a fast and lightweight alignment viewer and editor for large datasets. *Bioinformatics* 30: 3276–3278. https://doi.org/10.1093/bioinformatics/btu531
14. Londoño-Burbano A, Reis RE. 2021. A combined molecular and morphological phylogeny of the *Loricariinae* (*Siluriformes*: *Loricariidae*), with emphasis on the *Harttiini* and *Farlowellini*. *PLoS ONE* 16(3): e0247747. https://doi.org/10.1371/journal.pone.0247747
15. Lujan NK, Armbruster JW, Lovejoy NR, López-Fernández H. 2015. Multilocus molecular phylogeny of the suckermouth armored catfishes (*Siluriformes*: *Loricariidae*) with a focus on subfamily *Hypostominae*. *Molecular Phylogenetics and Evolution* 82: 269–288. https://doi.org/10.1016/j.ympev.2014.08.020
16. Pereira EHL, Reis RE, Souza PFM, Lazzarotto H. 2003. A new species of the loricariid catfish genus *Hemipsilichthys* from southern Rio de Janeiro coastal rivers, southeastern Brazil (*Teleostei*: *Siluriformes*). *Zootaxa* 285: 1–10. https://doi.org/10.11646/zootaxa.285.1.1
17. Rambaut A. 2018. FigTree v1.4.4. http://tree.bio.ed.ac.uk/software/figtree/
18. Ray CK, Armbruster JW. 2016. The genera *Isorineloricaria* and *Aphanotorulus* (*Siluriformes*: *Loricariidae*) with description of a new species. *Zootaxa* 4072(5): 501–539. https://doi.org/10.11646/zootaxa.4072.5.1
19. Reis RE, Pereira EHL, Armbruster JW. 2006. *Delturinae*, a new loricariid catfish subfamily (*Teleostei*, *Siluriformes*), with revisions of *Delturus* and *Hemipsilichthys*. *Zoological Journal of the Linnean Society* 147: 277–299. https://doi.org/10.1111/j.1096-3642.2006.00229.x
20. Roxo FF, Albert JS, Silva GSC, Zawadzki CH, Foresti F, Oliveira C. 2014. Molecular phylogeny and biogeographic history of the armored Neotropical catfish subfamilies *Hypoptopomatinae*, *Neoplecostominae* and *Otothyrinae* (*Siluriformes*: *Loricariidae*). *PLoS ONE* 9(8): e105564. https://pmc.ncbi.nlm.nih.gov/articles/PMC4141799 https://doi.org/10.1371/journal.pone.0105564
21. Roxo FF, Ochoa LE, Sabaj MH, Lujan NK, Covain R, Silva GSC, et al. 2019. Phylogenomic reappraisal of the Neotropical catfish family *Loricariidae* (*Teleostei*: *Siluriformes*) using ultraconserved elements. *Molecular Phylogenetics and Evolution* 135: 148–165. https://doi.org/10.1016/j.ympev.2019.02.017
22. Ward RD, Zemlak TS, Innes BH, Last PR, Hebert PDN. 2005. DNA barcoding Australia's fish species. *Philosophical Transactions of the Royal Society B* 360: 1847–1857. https://doi.org/10.1098/rstb.2005.1716
23. Weber C, Covain R, Fisch-Muller S. 2012. Identity of *Hypostomus plecostomus* (Linnaeus, 1758), with an overview of *Hypostomus* species from the Guianas (*Teleostei*: *Siluriformes*: *Loricariidae*). *Cybium* 36(1): 195–227. https://doi.org/10.26028/cybium/2012-361-012
24. Wong TKF, Ly-Trong N, Ren H, Demotte P, Banos H, Roger AJ, et al. 2026. IQ-TREE 3: phylogenomic inference software using complex evolutionary models. *Molecular Biology and Evolution* msag117. https://doi.org/10.1093/molbev/msag117
25. Wu L-W, Liu C-C, Lin S-M. 2011. Identification of exotic sailfin catfish species (*Pterygoplichthys*, *Loricariidae*) in Taiwan based on morphology and mtDNA sequences. *Zoological Studies* 50(2): 235–246. https://zoolstud.sinica.edu.tw/issue.php?id=1076
    
    
    
    

## Appendix A. Species descriptions

Authorities, maximum sizes, distributions and diagnostic traits are from FishBase (Froese & Pauly 2026) and the original descriptions or revisions cited there: Pereira et al. 2003; Aquino & Schaefer 2010; Covain et al. 2012; Weber et al. 2012; Armbruster et al. 2015; Ray & Armbruster 2016. An author in parentheses means the species was first described in a different genus. "Concordance with genetics" compares these traits with the tree position (UFBot) and *p*-distances in each table. SL = standard length; TL = total length.

### A1. *Hemipsilichthys nimius* Pereira, Reis, Souza & Lazzarotto, 2003

![Hemipsilichthys nimius](misc/species/Hemipsilichthys_nimius.jpg)

|                         |                                                                                                                                                 |
| ----------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------- |
| Role                    | In-group                                                                                                                                        |
| Classification          | *Loricariidae*: *Delturinae*                                                                                                                    |
| GenBank COI             | [MG825032.1](https://www.ncbi.nlm.nih.gov/nuccore/MG825032.1), 658 bp                                                                           |
| Sister on ML tree       | clade of 2 taxa (UFBoot 36)                                                                                                                     |
| Nearest by *p*-distance | *Loricariichthys platymetopon* (15.9%)                                                                                                          |
| Genetic note            | Long branch (16–20% from all taxa); its position inside *Loricariinae* is likely an artefact (*Delturinae* is sister to all other loricariids). |

**Diagnostic morphology:** Member of *Delturinae*, which is set apart from all other loricariids by a postdorsal ridge of raised median plates and an adipose-fin membrane. Within its genus it usually has eight branched dorsal-fin rays (seven in close relatives), a dorsal-fin membrane that extends back to join the body, a V-shaped spinelet with a working dorsal-fin lock, and bicuspid teeth with equal cusps.

**Size and distribution:** Max. 10.5 cm SL. Perequê-Açu and Taquari river basins on the southern coast of Rio de Janeiro, SE Brazil (Atlantic Forest), in streams at about 100–370 m elevation.

**Concordance with genetics:** **No.** Its external anatomy places *Delturinae* outside every other subfamily, and genomic data put it sister to the rest of the family. COI instead nests it inside *Loricariinae* with weak support (36). It is 16–20% from every taxon, so the long branch, not real relationship, decides its position. Only the size of its distances agrees with its morphological distinctness.

### A2. *Hypoptopoma incognitum* Aquino & Schaefer, 2010

![Hypoptopoma incognitum](misc/species/Hypoptopoma_incognitum.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Hypoptopomatinae*                                    |
| GenBank COI             | [KP772573.1](https://www.ncbi.nlm.nih.gov/nuccore/KP772573.1), 594 bp |
| Sister on ML tree       | clade of 2 taxa (UFBoot 69)                                           |
| Nearest by *p*-distance | *Otocinclus affinis* (15.3%)                                          |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** *Hypoptopoma* is the only loricariid genus with a laterally expanded nuchal plate. Its caudal peduncle is oval and deep in cross-section, and adults carry a column of enlarged, flattened odontodes along the rear edge of the trunk plates. This species also has a patch of odontodes on the cleithrum at the gill opening (shared only with *H. elongatum*) and light-brown caudal-fin lobes.

**Size and distribution:** Max. 10.8 cm SL, among the largest members of *Hypoptopomatinae*. Central and lower Amazon basin, including the Tocantins, and coastal rivers of NE Brazil.

**Concordance with genetics:** **Partly.** It joins *Otocinclus* in *Hypoptopomatinae* sensu stricto, matching their shared subfamily traits, but support is weak (69). Its 15.3% distance to the nearest taxon and long terminal branch suggest COI has saturated at this depth.

### A3. *Otocinclus affinis* Steindachner, 1877

![Otocinclus affinis](misc/species/Otocinclus_affinis.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Hypoptopomatinae*                                    |
| GenBank COI             | [EU359431.1](https://www.ncbi.nlm.nih.gov/nuccore/EU359431.1), 696 bp |
| Sister on ML tree       | *Otocinclus hoppei* (UFBoot 99)                                       |
| Nearest by *p*-distance | *Otocinclus hoppei* (11.1%)                                           |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** Dwarf otocinclus with no adipose fin, the feature that separates *Otocinclus* from *Parotocinclus*. Golden ground colour with a narrow dark lateral stripe. Fish sold as "*O. affinis*" in the aquarium trade are usually other species (e.g. *O. vittatus*), and the true species is rarely imported.

**Size and distribution:** Max. 5.0 cm SL. Coastal streams around Rio de Janeiro, SE Brazil; type locality near Santa Cruz.

**Concordance with genetics:** **Yes.** It pairs with *O. hoppei* (99), in line with their shared generic traits. Their 11.1% distance is high for congeners, which fits their separation (Atlantic coast vs. Amazon) and suggests a long independent history.

### A4. *Otocinclus hoppei* Miranda Ribeiro, 1939

![Otocinclus hoppei](misc/species/Otocinclus_hoppei.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Hypoptopomatinae*                                    |
| GenBank COI             | [KM104504.1](https://www.ncbi.nlm.nih.gov/nuccore/KM104504.1), 534 bp |
| Sister on ML tree       | *Otocinclus affinis* (UFBoot 99)                                      |
| Nearest by *p*-distance | *Otocinclus affinis* (11.1%)                                          |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** Very small *Otocinclus*, lacking an adipose fin. Females are larger and broader than males, most visibly from above.

**Size and distribution:** Max. 3.3 cm SL. Amazon basin; type locality the Amazon at Belém, Pará, Brazil.

**Concordance with genetics:** **Yes.** Sister to *O. affinis* (99), consistent with the genus diagnosis. Their 11.1% divergence parallels their geographic separation.

### A5. *Kronichthys heylandi* (Boulenger, 1900)

![Kronichthys heylandi](misc/species/Kronichthys_heylandi.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Neoplecostominae*                                    |
| GenBank COI             | [MW150965.1](https://www.ncbi.nlm.nih.gov/nuccore/MW150965.1), 519 bp |
| Sister on ML tree       | *Neoplecostomus microps* (UFBoot 98)                                  |
| Nearest by *p*-distance | *Neoplecostomus microps* (12.7%)                                      |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** Originally described as *Plecostomus heylandi*. Moved to *Kronichthys* by Miranda Ribeiro (1918) and redescribed by Gosline (1947). The genus is now placed in *Neoplecostominae*.

**Size and distribution:** Max. 15.0 cm TL (8.8 cm SL in females). Coastal streams of eastern Brazil between Santos and Rio de Janeiro, over rocky and sandy bottoms.

**Concordance with genetics:** **Yes.** It pairs with *Neoplecostomus microps* (98, 12.7%), recovering *Neoplecostominae*. This also shows that its workbook label (*Hypoptopomatinae*) is outdated.

### A6. *Neoplecostomus microps* (Steindachner, 1877)

![Neoplecostomus microps](misc/species/Neoplecostomus_microps.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Neoplecostominae*                                    |
| GenBank COI             | [EU359429.1](https://www.ncbi.nlm.nih.gov/nuccore/EU359429.1), 655 bp |
| Sister on ML tree       | *Kronichthys heylandi* (UFBoot 98)                                    |
| Nearest by *p*-distance | *Kronichthys heylandi* (12.7%)                                        |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** Elongate, rapids-dwelling cascudo; the type species of *Neoplecostomus*. Sexually dimorphic: males have an epidermal growth along the pectoral-fin spine and separate anal and urogenital papillae, which are merged in females.

**Size and distribution:** Max. 10.2 cm SL. Paraíba do Sul basin and adjacent coastal rivers of Rio de Janeiro State, Brazil, restricted to fast-flowing stretches with stones and boulders.

**Concordance with genetics:** **Yes.** Sister to *Kronichthys* (98), together forming *Neoplecostominae*, as morphology-based placements also suggest.

### A7. *Parotocinclus maculicauda* (Steindachner, 1877)

![Parotocinclus maculicauda](misc/species/Parotocinclus_maculicauda.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Otothyrinae*                                         |
| GenBank COI             | [MG825033.1](https://www.ncbi.nlm.nih.gov/nuccore/MG825033.1), 658 bp |
| Sister on ML tree       | *Schizolecis guentheri* (UFBoot 100)                                  |
| Nearest by *p*-distance | *Schizolecis guentheri* (8.1%)                                        |
| Genetic note            | Failed IQ-TREE base-composition test (p = 0.0047).                    |

**Diagnostic morphology:** Small otothyrine *with* an adipose fin, which distinguishes *Parotocinclus* from *Otocinclus*. Mottled golden-brown body with a red blotch on the caudal peduncle, which gives the species its name. Dorsal I,7; anal I,5; about 24 lateral scutes.

**Size and distribution:** Max. 6.1 cm TL. Coastal rivers of SE Brazil from Santa Catarina to Rio de Janeiro.

**Concordance with genetics:** **Yes.** It pairs with *Schizolecis* (100, 8.1%), recovering *Otothyrinae*. Despite looking like an *Otocinclus*, it groups away from that genus, so COI follows the subfamily split rather than overall appearance. Its sequence failed IQ-TREE's composition test, so its branch length should be read with caution.

### A8. *Schizolecis guentheri* (Miranda Ribeiro, 1918)

![Schizolecis guentheri](misc/species/Schizolecis_guentheri.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Otothyrinae*                                         |
| GenBank COI             | [GU702294.1](https://www.ncbi.nlm.nih.gov/nuccore/GU702294.1), 655 bp |
| Sister on ML tree       | *Parotocinclus maculicauda* (UFBoot 100)                              |
| Nearest by *p*-distance | *Parotocinclus maculicauda* (8.1%)                                    |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** Only species in its genus; a dwarf otothyrine. Often spelled *guntheri*; *guentheri* is the corrected spelling. Grazes microscopic algae, mainly diatoms and green algae, from rocks and plants.

**Size and distribution:** Max. 4.0 cm SL (3.1 cm in females). SE Brazil from northern Santa Catarina to northern Rio de Janeiro, in shallow, slow backwaters (≤ 30 cm deep) with rocky and sandy bottoms.

**Concordance with genetics:** **Yes.** Sister to *Parotocinclus maculicauda* (100, 8.1%), consistent with both being placed in *Otothyrinae*.

### A9. *Ancistomus snethlageae* (Steindachner, 1911)

![Ancistomus snethlageae](misc/species/Ancistomus_snethlageae.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Hypostominae* (*Peckoltia* clade)                    |
| GenBank COI             | [MN854628.1](https://www.ncbi.nlm.nih.gov/nuccore/MN854628.1), 631 bp |
| Sister on ML tree       | *Aphanotorulus emarginatus* (UFBoot 93)                               |
| Nearest by *p*-distance | *Hypostomus affinis* (7.2%)                                           |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** Known in the trade as the "ghost pleco" (L141/L215). Tail fin with a white to bluish-white margin; the Xingu form (L161) has a yellow margin. It has been placed in *Ancistrus*, *Hemiancistrus*, *Lasiancistrus* and *Peckoltia*, and was moved to *Ancistomus* in 2015.

**Size and distribution:** Max. 22 cm TL. Endemic to the Tapajós basin (middle Tapajós and Jamanxim rivers), Pará, Brazil.

**Concordance with genetics:** **Partly.** It sits within *Hypostominae* as expected but pairs with *Aphanotorulus* (93), and its nearest sequence is *Hypostomus affinis* (7.2%). Its long history of generic reassignment shows that external traits have not reliably tracked its relationships, which COI also shows.

### A10. *Ancistrus multispinis* (Regan, 1912)

![Ancistrus multispinis](misc/species/Ancistrus_multispinis.jpg)

|                         |                                                                                                                                                                                                                                             |
| ----------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Role                    | In-group                                                                                                                                                                                                                                    |
| Classification          | *Loricariidae*: *Hypostominae*: *Ancistrini*                                                                                                                                                                                                |
| GenBank COI             | [MG825030.1](https://www.ncbi.nlm.nih.gov/nuccore/MG825030.1), 656 bp                                                                                                                                                                       |
| Sister on ML tree       | *Ancistrus temminckii* (UFBoot 100)                                                                                                                                                                                                         |
| Nearest by *p*-distance | *Ancistrus temminckii* (6.9%)                                                                                                                                                                                                               |
| Genetic note            | GenBank record is titled *Peckoltia multispinis*, a name that belongs to a different Amazonian species (Armbruster 2008). The MNLM voucher series and the 100% grouping with *A. temminckii* fit the south-east Brazilian *A. multispinis*. |

**Diagnostic morphology:** Bristlenose: mature males, and sometimes females, grow soft fleshy tentacles on the snout, a trait unique to *Ancistrus*. 20–25 evertible interopercular spines (hence *multispinis*). The GenBank record is labelled *Peckoltia multispinis*, a different species (see Table 3).

**Size and distribution:** Max. 14.2 cm SL. Atlantic coastal drainages of eastern Brazil, from the Macacu River south to the Maquiné River.

**Concordance with genetics:** **Yes.** It pairs with *A. temminckii* (100, 6.9%), confirming that the sequence belongs to *Ancistrus* despite the GenBank label. Snout tentacles and COI agree on the genus.

### A11. *Ancistrus temminckii* (Valenciennes, 1840)

![Ancistrus temminckii](misc/species/Ancistrus_temminckii.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Hypostominae*: *Ancistrini*                          |
| GenBank COI             | [MZ051822.1](https://www.ncbi.nlm.nih.gov/nuccore/MZ051822.1), 650 bp |
| Sister on ML tree       | *Ancistrus multispinis* (UFBoot 100)                                  |
| Nearest by *p*-distance | *Ancistrus multispinis* (6.9%)                                        |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** Bristlenose with fleshy snout tentacles, best developed in males. Fish sold as *A. temminckii* in the trade are usually *Ancistrus* cf. *cirrhosus* of unknown origin.

**Size and distribution:** Max. 9.8 cm SL. Saramacca, Suriname, Commewijne and Maroni basins of Suriname and French Guiana.

**Concordance with genetics:** **Yes.** Sister to *A. multispinis* (100). A 6.9% divergence between Guiana Shield and SE Brazilian populations is reasonable for congeners.

### A12. *Aphanotorulus emarginatus* (Valenciennes, 1840)

![Aphanotorulus emarginatus](misc/species/Aphanotorulus_emarginatus.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Hypostominae*: *Hypostomini*                         |
| GenBank COI             | [MN854527.1](https://www.ncbi.nlm.nih.gov/nuccore/MN854527.1), 691 bp |
| Sister on ML tree       | *Ancistomus snethlageae* (UFBoot 93)                                  |
| Nearest by *p*-distance | *Ancistomus snethlageae* (7.8%)                                       |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** Flattened hypostomine with a long, crescent-shaped tail fin edged in red or orange (L011, "red-fin thresher pleco"). The rear edge of the oral disk is jagged, the caudal peduncle is oval in cross-section, and adult males develop odontodes on the pectoral fins and rear body plates. Formerly placed in *Hypostomus* and *Squaliforma*.

**Size and distribution:** Max. 33.6 cm TL. Upper Orinoco (except the Apure), the Essequibo, and the lower Amazon, including the Negro, Tapajós and Xingu.

**Concordance with genetics:** **Partly.** It sits in *Hypostominae* and pairs with *Ancistomus* (93) rather than with *Hypostomus*, where it was long classified. This agrees with its recent transfer to *Aphanotorulus*.

### A13. *Hypostomus affinis* (Steindachner, 1877)

![Hypostomus affinis](misc/species/Hypostomus_affinis.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Hypostominae*: *Hypostomini*                         |
| GenBank COI             | [MK355285.1](https://www.ncbi.nlm.nih.gov/nuccore/MK355285.1), 655 bp |
| Sister on ML tree       | *Hypostomus ancistroides* (UFBoot 96)                                 |
| Nearest by *p*-distance | *Hypostomus ancistroides* (3.8%)                                      |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** Large, heavily plated *Hypostomus* with one main postsupraoccipital plate and four lateral ridges on the flanks. Adults are covered in numerous black spots; *H. luetkeni* is more uniformly dark.

**Size and distribution:** Max. 39.7 cm SL. Paraíba do Sul and Doce basins and coastal rivers of SE Brazil, in both slow and fast stretches over rocky or sandy-rocky bottoms. Juveniles shelter in riparian vegetation.

**Concordance with genetics:** **Yes.** It pairs with *H. ancistroides* (96, 3.8%), consistent with shared *Hypostomus* traits.

### A14. *Hypostomus ancistroides* (Ihering, 1911)

![Hypostomus ancistroides](misc/species/Hypostomus_ancistroides.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Hypostominae*: *Hypostomini*                         |
| GenBank COI             | [MK464111.1](https://www.ncbi.nlm.nih.gov/nuccore/MK464111.1), 652 bp |
| Sister on ML tree       | *Hypostomus affinis* (UFBoot 96)                                      |
| Nearest by *p*-distance | *Hypostomus affinis* (3.8%)                                           |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** Deep-bodied *Hypostomus*; the name means "*Ancistrus*-like". Brown with dark-brown blotches, mostly on the back; dark fins with black spots. The underside of the head has no plates, unlike some neighbouring congeners.

**Size and distribution:** Max. 27.6 cm SL. Upper Paraná basin (Tietê and Paranapanema systems), São Paulo State, Brazil.

**Concordance with genetics:** **Yes.** Sister to *H. affinis* (96). The low 3.8% divergence fits two congeners from neighbouring basins.

### A15. *Hypostomus plecostomus* (Linnaeus, 1758)

![Hypostomus plecostomus](misc/species/Hypostomus_plecostomus.jpg)

|                         |                                                                                             |
| ----------------------- | ------------------------------------------------------------------------------------------- |
| Role                    | In-group                                                                                    |
| Classification          | *Loricariidae*: *Hypostominae*: *Hypostomini*                                               |
| GenBank COI             | [JN026851.1](https://www.ncbi.nlm.nih.gov/nuccore/JN026851.1), 658 bp                       |
| Sister on ML tree       | *Pterygoplichthys ambrosettii* (UFBoot 82)                                                  |
| Nearest by *p*-distance | *Pterygoplichthys ambrosettii* (0.0%)                                                       |
| Genetic note            | Pet-shop voucher; 0.0–0.8% from *Pterygoplichthys*. Probably a misidentified sailfin pleco. |

**Diagnostic morphology:** The original "pleco", type species of *Hypostomus*. Its identity was fixed by Weber, Covain & Fisch-Muller (2012) in a review of the Guiana Shield species. Like most *Hypostomus*, it should have about 7–8 branched dorsal-fin rays; *Pterygoplichthys* has 10 or more.

**Size and distribution:** Max. 25 cm SL. Guiana Shield rivers (Weber et al. 2012). The sequenced voucher came from a pet shop.

**Concordance with genetics:** **No.** The sequence is 0.0–0.8% from three *Pterygoplichthys* species and 6.3–7.1% from other *Hypostomus*, so the specimen is almost certainly a misidentified sailfin pleco. Counting its dorsal-fin rays would settle this, because 10 or more would confirm *Pterygoplichthys*.

### A16. *Pterygoplichthys ambrosettii* (Holmberg, 1893)

![Pterygoplichthys ambrosettii](misc/species/Pterygoplichthys_ambrosettii.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Hypostominae*: *Hypostomini*                         |
| GenBank COI             | [PX916258.1](https://www.ncbi.nlm.nih.gov/nuccore/PX916258.1), 653 bp |
| Sister on ML tree       | *Hypostomus plecostomus* (UFBoot 82)                                  |
| Nearest by *p*-distance | *Hypostomus plecostomus* (0.0%)                                       |
| Genetic note            | 0.0% from *P. disjunctivus*; COI does not separate sailfin plecos.    |

**Diagnostic morphology:** Large sailfin pleco ("snow king pleco") with 10 or more dorsal-fin rays, the key *Pterygoplichthys* character. Formerly known as *Liposarcus anisitsi*.

**Size and distribution:** Max. 54.9 cm TL, 2.3 kg. Paraguay, middle Paraná, Bermejo and Uruguay basins.

**Concordance with genetics:** **No (species level).** It is 0.0% from *P. disjunctivus* even though the two come from different basins (Paraná vs. Madeira) and differ in colour. COI confirms the genus but cannot separate its species.

### A17. *Pterygoplichthys disjunctivus* (Weber, 1991)

![Pterygoplichthys disjunctivus](misc/species/Pterygoplichthys_disjunctivus.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Hypostominae*: *Hypostomini*                         |
| GenBank COI             | [PX916271.1](https://www.ncbi.nlm.nih.gov/nuccore/PX916271.1), 657 bp |
| Sister on ML tree       | clade of 2 taxa (UFBoot 93)                                           |
| Nearest by *p*-distance | *Pterygoplichthys ambrosettii* (0.0%)                                 |
| Genetic note            | 0.0% from *P. ambrosettii*.                                           |

**Diagnostic morphology:** Vermiculated sailfin catfish: 10–14 dorsal-fin rays. The back is marked with light spots that become chevrons towards the tail, and the belly has dark and light vermiculations of equal width. It has an enlarged stomach used in air-breathing.

**Size and distribution:** Max. 70 cm TL. Native to the Madeira basin (Bolivia, Brazil), in floodplain lakes, swamps and low-oxygen waters; widely invasive.

**Concordance with genetics:** **No (species level).** Its vermiculated belly pattern separates it from *P. pardalis* by eye, but its COI is identical to *P. ambrosettii* and 0.6% from *P. pardalis*. This matches reports that COI cannot separate these species and that they may hybridize.

### A18. *Pterygoplichthys pardalis* (Castelnau, 1855)

![Pterygoplichthys pardalis](misc/species/Pterygoplichthys_pardalis.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Hypostominae*: *Hypostomini*                         |
| GenBank COI             | [QB373729.1](https://www.ncbi.nlm.nih.gov/nuccore/QB373729.1), 656 bp |
| Sister on ML tree       | clade of 3 taxa (UFBoot 94)                                           |
| Nearest by *p*-distance | *Pterygoplichthys ambrosettii* (0.6%)                                 |
| Genetic note            | 0.6% from *P. ambrosettii* and *P. disjunctivus*.                     |

**Diagnostic morphology:** Amazon sailfin catfish: 11–13 dorsal-fin rays, with round, leopard-like dark spots on a light background (*pardalis* = leopard). One of the fish most often sold as the "common pleco".

**Size and distribution:** Max. about 42 cm SL. Lower, middle and upper Amazon basin; introduced and invasive on several continents.

**Concordance with genetics:** **Partly.** It sits at the base of the *Pterygoplichthys* group (94) but only 0.6% from its congeners, so its spotted pattern is not reflected in COI.

### A19. *Harttiella crassicauda* (Boeseman, 1953)

![Harttiella crassicauda](misc/species/Harttiella_crassicauda.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Loricariinae*: *Harttiini*                           |
| GenBank COI             | [JF292270.1](https://www.ncbi.nlm.nih.gov/nuccore/JF292270.1), 594 bp |
| Sister on ML tree       | *Harttiella pilosa* (UFBoot 86)                                       |
| Nearest by *p*-distance | *Harttiella parva* (3.0%)                                             |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** Dwarf, flattened harttiine of the stocky "*crassicauda* group", with a short caudal peduncle (about 36% of SL). Males develop odontodes on the pectoral fins. Listed as Endangered.

**Size and distribution:** Max. 4.9 cm SL. Marowijne (Maroni) basin, Nassau Mountains, Suriname, in a small forest creek with cascades and sandy-rocky bottom.

**Concordance with genetics:** **Partly.** It sits in a weakly supported cluster with *H. parva* (77), another stocky species. Its sister, however, is *H. pilosa* (86), a species whose body proportions place it in the slender *longicauda* group.

### A20. *Harttiella intermedia* Covain & Fisch-Muller, 2012

![Harttiella intermedia](misc/species/Harttiella_intermedia.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Loricariinae*: *Harttiini*                           |
| GenBank COI             | [JF292285.1](https://www.ncbi.nlm.nih.gov/nuccore/JF292285.1), 594 bp |
| Sister on ML tree       | *Harttiella longicauda* (UFBoot 99)                                   |
| Nearest by *p*-distance | *Harttiella longicauda* (0.3%)                                        |
| Genetic note            | Only 0.3% from *H. longicauda* despite morphometric differences.      |

**Diagnostic morphology:** Stocky body like the *crassicauda* group, with a deeper body at the dorsal-fin origin (about 12.7% of SL) than slender congeners. The name refers to the conflict between its morphometrics and its genetics. Critically Endangered.

**Size and distribution:** Max. 3.5 cm SL. Known only from the headwaters of Crique Grand Leblond, Trinité Massif, French Guiana.

**Concordance with genetics:** **No.** It looks like a *crassicauda*-group species, but its COI is 0.3% from the slender *H. longicauda* (99). This is the clearest case in the dataset of visible shape and barcode disagreeing.

### A21. *Harttiella longicauda* Covain & Fisch-Muller, 2012

![Harttiella longicauda](misc/species/Harttiella_longicauda.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Loricariinae*: *Harttiini*                           |
| GenBank COI             | [JF292283.1](https://www.ncbi.nlm.nih.gov/nuccore/JF292283.1), 594 bp |
| Sister on ML tree       | *Harttiella intermedia* (UFBoot 99)                                   |
| Nearest by *p*-distance | *Harttiella intermedia* (0.3%)                                        |
| Genetic note            | Only 0.3% from *H. intermedia*.                                       |

**Diagnostic morphology:** Slender "*longicauda* group" species with a long, very thin caudal peduncle (minimum depth about 2.5% of SL). It also has shorter pelvic spines and a narrower interorbital than its congeners. Vulnerable.

**Size and distribution:** Max. 5.2 cm SL. Mountain streams of the Trinité and Balenfois massifs, northern French Guiana.

**Concordance with genetics:** **Partly.** Sister to *H. intermedia* at only 0.3% (99) despite clearly different body shapes, so here COI groups species that morphology separates.

### A22. *Harttiella lucifer* Covain & Fisch-Muller, 2012

![Harttiella lucifer](misc/species/Harttiella_lucifer.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Loricariinae*: *Harttiini*                           |
| GenBank COI             | [MZ051143.1](https://www.ncbi.nlm.nih.gov/nuccore/MZ051143.1), 638 bp |
| Sister on ML tree       | clade of 5 taxa (UFBoot 100)                                          |
| Nearest by *p*-distance | *Harttiella longicauda* (10.1%)                                       |
| Genetic note            | Most divergent *Harttiella* (10.1–10.6%).                             |

**Diagnostic morphology:** Has no unique external character; it differs from congeners only in proportions, such as a longer caudal peduncle (about 44% of SL) than other *crassicauda*-group species. Its barcode is the most divergent in the genus.

**Size and distribution:** Lucifer and Galbao massifs, central French Guiana. *[Max. size not given in the sources consulted.]*

**Concordance with genetics:** **Genetics outperforms morphology.** It is sister to all other *Harttiella* (100) and 10.1–10.6% from them, yet its body shape does not single it out. COI detects a deep lineage that morphology barely shows.

### A23. *Harttiella parva* Covain & Fisch-Muller, 2012

![Harttiella parva](misc/species/Harttiella_parva.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Loricariinae*: *Harttiini*                           |
| GenBank COI             | [JF292276.1](https://www.ncbi.nlm.nih.gov/nuccore/JF292276.1), 594 bp |
| Sister on ML tree       | clade of 2 taxa (UFBoot 77)                                           |
| Nearest by *p*-distance | *Harttiella crassicauda* (3.0%)                                       |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** Smallest *Harttiella*: sexually mature at about 25 mm SL (about 30 mm in congeners). Distinctly banded tail fin, and a caudal peduncle of intermediate length (about 40% of SL).

**Size and distribution:** Max. 3.1 cm SL. Known only from a small forest creek in the Atachi Bakka Mountains, French Guiana.

**Concordance with genetics:** **Yes.** It clusters with *H. crassicauda* and *H. pilosa* (77) at about 3.0%, consistent with its intermediate, *crassicauda*-like proportions.

### A24. *Harttiella pilosa* Covain & Fisch-Muller, 2012

![Harttiella pilosa](misc/species/Harttiella_pilosa.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Loricariinae*: *Harttiini*                           |
| GenBank COI             | [JF292273.1](https://www.ncbi.nlm.nih.gov/nuccore/JF292273.1), 594 bp |
| Sister on ML tree       | *Harttiella crassicauda* (UFBoot 86)                                  |
| Nearest by *p*-distance | *Harttiella parva* (3.0%)                                             |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** Rough, "hairy" appearance from dense odontodes, especially on the male head (*pilosa* = hairy). Shorter head (about 23.7% of SL) and deeper body than other *longicauda*-group species. Critically Endangered.

**Size and distribution:** Max. 4.0 cm SL. Known only from Crique Grillon, a tributary of the Orapu River, Tortue Mountains, French Guiana.

**Concordance with genetics:** **No (group level).** Its proportions place it in the slender *longicauda* group, but COI makes it sister to the stocky *H. crassicauda* (86). Its unique hispid look and its own barcode both mark it as a distinct species.

### A25. *Loricaria cataphracta* Linnaeus, 1758

![Loricaria cataphracta](misc/species/Loricaria_cataphracta.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Loricariinae*: *Loricariini*                         |
| GenBank COI             | [KP772582.1](https://www.ncbi.nlm.nih.gov/nuccore/KP772582.1), 627 bp |
| Sister on ML tree       | *Sturisomatichthys panamensis* (UFBoot 50)                            |
| Nearest by *p*-distance | *Loricariichthys platymetopon* (12.9%)                                |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** Whiptail with the *Loricariinae* body plan: a long, flattened caudal peduncle and no adipose fin. The lips are heavily fringed, more so than in *Rineloricaria*. Parents carry the eggs attached to their bodies.

**Size and distribution:** Max. 29.5 cm SL. Amazon basin and coastal rivers of the Guianas; type locality the mouth of the Marowijne River, Suriname.

**Concordance with genetics:** **Partly.** It falls in *Loricariinae* as expected, but pairs with *Sturisomatichthys* (*Farlowellini*) with very weak support (50) rather than with the other *Loricariini* (*Loricariichthys*, *Rineloricaria*). Tribe-level placement is not resolved.

### A26. *Loricariichthys castaneus* (Castelnau, 1855)

![Loricariichthys castaneus](misc/species/Loricariichthys_castaneus.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Loricariinae*: *Loricariini*                         |
| GenBank COI             | [MG825013.1](https://www.ncbi.nlm.nih.gov/nuccore/MG825013.1), 658 bp |
| Sister on ML tree       | *Loricariichthys platymetopon* (UFBoot 95)                            |
| Nearest by *p*-distance | *Loricariichthys platymetopon* (10.6%)                                |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** Large whiptail with the long, flattened tail and no adipose fin typical of *Loricariinae*. Feeds largely on detritus and sediment.

**Size and distribution:** Max. 39.6 cm TL. Coastal streams of SE Brazil from southern São Paulo to northern Espírito Santo, including the Paraíba do Sul basin.

**Concordance with genetics:** **Yes.** It pairs with *L. platymetopon* (95, 10.6%), matching their shared genus. The high distance fits their separate basins (Atlantic coast vs. La Plata).

### A27. *Loricariichthys platymetopon* Isbrücker & Nijssen, 1979

![Loricariichthys platymetopon](misc/species/Loricariichthys_platymetopon.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Loricariinae*: *Loricariini*                         |
| GenBank COI             | [GU701638.1](https://www.ncbi.nlm.nih.gov/nuccore/GU701638.1), 652 bp |
| Sister on ML tree       | *Loricariichthys castaneus* (UFBoot 95)                               |
| Nearest by *p*-distance | *Loricariichthys castaneus* (10.6%)                                   |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** Whiptail with a broad interorbital area (*platymetopon* = broad forehead), a short snout and clear fins with a few dark-brown spots.

**Size and distribution:** Max. 38.3 cm TL. Río de la Plata basin; introduced to the upper Paraná after the Itaipu Reservoir was filled.

**Concordance with genetics:** **Yes.** Sister to *L. castaneus* (95). The two species, from separate basins and with different head shapes, are well separated by COI.

### A28. *Rineloricaria lanceolata* (Günther, 1868)

![Rineloricaria lanceolata](misc/species/Rineloricaria_lanceolata.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Loricariinae*: *Loricariini*                         |
| GenBank COI             | [KM104510.1](https://www.ncbi.nlm.nih.gov/nuccore/KM104510.1), 534 bp |
| Sister on ML tree       | clade of 11 taxa (UFBoot 90)                                          |
| Nearest by *p*-distance | *Sturisomatichthys panamensis* (15.4%)                                |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** Small whiptail ("chocolate whiptail") with very variable colour. Mature males grow bristle-like odontodes, and the position of these bristles was used to separate *Hemiloricaria*. Spawns in caves.

**Size and distribution:** Max. 12.3 cm TL. Upper Amazon (Peru, Ecuador); type locality a tributary of the Huallaga River, Peru.

**Concordance with genetics:** **Partly.** It is placed in *Loricariinae* as sister to the rest of the subfamily (90), but morphology would group it with the other *Loricariini*. Its 15.4% distance to the nearest taxon and its shorter sequence (534 bp) limit the resolution.

### A29. *Sturisomatichthys panamensis* (Eigenmann & Eigenmann, 1889)

![Sturisomatichthys panamensis](misc/species/Sturisomatichthys_panamensis.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | In-group                                                              |
| Classification          | *Loricariidae*: *Loricariinae*: *Farlowellini*                        |
| GenBank COI             | [MG937276.1](https://www.ncbi.nlm.nih.gov/nuccore/MG937276.1), 648 bp |
| Sister on ML tree       | *Loricaria cataphracta* (UFBoot 50)                                   |
| Nearest by *p*-distance | *Loricaria cataphracta* (13.0%)                                       |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** Very elongate "royal twig catfish" (*Farlowellini*). Its central belly plates are not arranged in clear rows, it has 15–18 plates in the middle lateral series, and dark spots usually mark one or more fins. Males guard eggs laid on plants or hard surfaces.

**Size and distribution:** Max. 26 cm SL. Pacific-slope rivers of Panama, Colombia and Ecuador, and Caribbean-slope rivers of Colombia, on the far side of the Andes from most loricariids.

**Concordance with genetics:** **Partly.** It belongs in *Loricariinae* as expected, but pairs with *Loricaria* only weakly (50), so COI does not recover *Farlowellini* as a separate lineage.

### A30. *Pseudorinelepis genibarbis* (Valenciennes, 1840)

![Pseudorinelepis genibarbis](misc/species/Pseudorinelepis_genibarbis.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | Out-group                                                             |
| Classification          | *Loricariidae*: *Rhinelepinae*                                        |
| GenBank COI             | [KT952452.1](https://www.ncbi.nlm.nih.gov/nuccore/KT952452.1), 685 bp |
| Sister on ML tree       | clade of 29 taxa                                                      |
| Nearest by *p*-distance | *Rhinelepis aspera* (12.3%)                                           |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** "Pinecone pleco": a heavily armoured rhinelepine with bristles on the cheeks (*genibarbis* = cheek beard). Dorsal II,7; anal I,5. Known to hold air for breathing.

**Size and distribution:** Max. 35.6 cm SL. Amazon and Orinoco lowlands (Brazil, Peru, Colombia, Ecuador), in sluggish streams, floodplain lakes and large rivers with very soft, acidic water.

**Concordance with genetics:** **Yes.** It groups with *Rhinelepis aspera* (12.3%) outside all in-group taxa, as expected for *Rhinelepinae*. This supports its use as an out-group.

### A31. *Rhinelepis aspera* Spix & Agassiz, 1829

![Rhinelepis aspera](misc/species/Rhinelepis_aspera.jpg)

|                         |                                                                       |
| ----------------------- | --------------------------------------------------------------------- |
| Role                    | Out-group                                                             |
| Classification          | *Loricariidae*: *Rhinelepinae*                                        |
| GenBank COI             | [HM376400.1](https://www.ncbi.nlm.nih.gov/nuccore/HM376400.1), 652 bp |
| Sister on ML tree       | clade of 29 taxa                                                      |
| Nearest by *p*-distance | *Pseudorinelepis genibarbis* (12.3%)                                  |
| Genetic note            | —                                                                     |

**Diagnostic morphology:** Large, thick-plated rhinelepine with no adipose fin and a rough body surface (*aspera* = rough). Uniformly dark grey, with no blotches on body or fins. Migratory within rivers.

**Size and distribution:** Max. 49 cm TL (44 cm SL), 2.2 kg; the largest loricariid in the São Francisco basin. São Francisco and upper Paraná basins, Brazil.

**Concordance with genetics:** **Yes.** It pairs with *Pseudorinelepis* (12.3%) and is 15–22% from all in-group species, consistent with *Rhinelepinae* as a separate lineage. It was used to root the tree.

## Appendix B. Code and data files

| File                                                 | Purpose                                                                                                                                         |
| ---------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------- |
| [`code/run_all.sh`](code/run_all.sh)                 | The master pipeline: reads the input workbooks, writes the helpers, fetches, filters, aligns, builds the tree, writes the tables                |
| [`code/fetch_sequences.py`](code/fetch_sequences.py) | Reads the species from an input workbook (.xlsx), searches NCBI, picks the best-length record, writes FASTA and provenance output               |
| [`code/filter_fasta.py`](code/filter_fasta.py)       | Length filter (400–900 bp)                                                                                                                      |
| [`code/relationships.py`](code/relationships.py)     | Parses `.mldist` and the Newick tree; writes the distance matrix and per-species relationship table (xlsx)                                      |
| [`code/enrich_base.py`](code/enrich_base.py)         | Reads each input workbook and writes it back with accession, length, NCBI title, URL and retrieval time added (`Base/*.xlsx`)                   |
| [`code/pdistance_stats.py`](code/pdistance_stats.py) | Uncorrected *p*-distances, group summaries, stop-codon check                                                                                    |
| [`code/make_figures.py`](code/make_figures.py)       | Figures 2–4                                                                                                                                     |
| `../Gene_data/Data/`, `../Gene_data/Vital/`          | Raw and aligned FASTA, IQ-TREE outputs, source and distance workbooks (.xlsx) (the `Gene_data` folder sits beside `Final_project` in Downloads) |
