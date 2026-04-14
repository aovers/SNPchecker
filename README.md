# SNPchecker

## Suggestions for a good README
Every project is different, so consider which of these sections apply to yours. The sections used in the template are suggestions for most open source projects. Also keep in mind that while a README can be too long and detailed, too long is better than too short. If you think your README is too long, consider utilizing another form of documentation rather than cutting out information.

## SNPchecker

## Description
SNPchecker goal is to improve the identitovigilance of NGS data.
SNPchecker identify the SNP of the samples and implement them in a database.

### Input
The input files are tab separated files or vcf files.
In these files the variants must be annotated with :
- associated gene
- cDNA annotation
- sequencing depth
- allelic frequencies
- gnomad frequencies

exemple of a tab separated file :
| gene  | c.DNA     | depth | AF  | GnomAD  |
|-------|-----------|-------|-----|---------|
| FGFR3 | c.1953G>A | 2531  | 99% | 0.95729 |
...


### Database file
Each sample will be implemented in the database directory, each sample will be assigned to one file.
The file doesn't contain the gnomad frequency nor the sequencing depth but the gene:c.DNA and allelic frequencies (1 = heterozygous, 2 = homozygous).

e.g :

NRAS:c.112-70C>T	2

RET:c.2608-147C>T	1
...

### Results
SNPchercker return the percentage of similarity between each sample pairs :
- 2 samples from the same individual will have a similatity > 0.8 (usually > 0.9)
- 2 samples from different individuals will have a similarity < 0.7 (usually < 0.6)

The similarity percentage is the ratio of the number of SNP in common divided by the number of SNP of the sample with the lowest number of SNP.

### Caveat
In many samples a variant may not be found because of insufficient sequencing depth, explaining that a pair of the same individual dont have a perfect similarity.

The percentage of similarity is based on the sample with the LOWEST number of SNP ; 2 samples with a very low sequencing depth may have a very high similarity based on a small number of SNP and generate false positives results.

## Installation
This tools only needs python 3 and native packages 

## Usage
Use examples liberally, and show the expected output if you can. It's helpful to have inline the smallest example of usage that you can demonstrate, while providing links to more sophisticated examples if they are too long to reasonably include in the README.

## Support
aovers@chu-besancon.fr