## Installation
### REQUIRED PYTHON 3.8(.20)

**HOW TO INSTALL:**
```sh
$ git clone https://github.com/nntavantzis/ptixiaki.git
$ cd ptixiaki
$ python3 -m venv venv
$ source .venv/bin/activate
$ pip install -r requirements.txt
```
**HOW TO UPDATE:**
```sh
$ cd ptixiaki
$ git pull
```

## Usage

### Input:

*Input format:*

```
VEP default output:

1   ##METADATA
2   #Uploaded_variation	Location	Allele	Gene	Feature	Feature_type	Consequence	cDNA_position	CDS_position	Protein_position	Amino_acids	Codons	Existing_variation	Extra
3   rs376342519	chr1:10617-10637	-	ENSG00000223972	ENST00000450305	Transcript	upstream_gene_variant	-	-	-	-	-	-	IMPACT=MODIFIER;DISTANCE=1373;STRAND=1
```

*To predict disrupted miRNAs:*

```sh
$ source .venv/bin/activate
$ python3 main.py -i path/to/input [-o path/to/output]
```

### Output:

`main.py` outputs 2 files, the modified VEP input (default `output/output_disrupted.tsv`) and the clean output that contains non-duplicate gene-miRNA pairs (default `output/clean_output_disrupted.tsv`).

*Default output example (output_disrupted.tsv):*
```
1   Uploaded_variation	Location	Allele	Gene	Gene_name	Feature	Feature_type	Consequence	cDNA_position	CDS_position	Protein_position	Amino_acids	Codons	Existing_variation	Extra	Sequence_exists	Disrupted_miRNA
2   chr1_71298_G/A	chr1:71298	A	ENSG00000186092	OR4F5	ENST00000641515	Transcript	3_prime_UTR_variant	2331	-	-	-	-	-	IMPACT=MODIFIER;STRAND=1	True	hsa-miR-224-5p;hsa-miR-3126-3p;hsa-miR-5586-3p;  ...
3   rs56972694	chr1:943527-943529	-	ENSG00000188976	NOC2L	ENST00000870725	Transcript	3_prime_UTR_variant 3483-3485	-	-	-	-	-	IMPACT=MODIFIER;STRAND=-1	True	hsa-miR-10399-3p;hsa-miR-2682-3p;hsa-miR-3915;  ...
```

*Clean output example (clean_output_disrupted.tsv):*
```
1   Gene	Gene_name	Disrupted_miRNA
2   ENSG00000001460	STPG1	hsa-miR-101-5p;hsa-miR-12116;hsa-miR-1228-3p;  ...
3   ENSG00000001461	NIPAL3	hsa-let-7a-2-3p;hsa-let-7c-3p;hsa-let-7c-5p;  ...
```
