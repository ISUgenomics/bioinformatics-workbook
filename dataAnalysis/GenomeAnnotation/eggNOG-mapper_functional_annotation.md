---
title: "Functional Annotation of Gene Models with eggNOG-mapper 3"
layout: single
author: Rick Masonbrink
author_profile: true
header:
  overlay_color: "444444"
  overlay_image: /assets/images/dna.jpg
---

## Background

Main software website links:

- [eggNOG-mapper GitHub repository](https://github.com/eggnogdb/eggnog-mapper)
- [eggNOG-mapper v3 documentation](https://github.com/eggnogdb/eggnog-mapper/blob/v3.0.0-beta6/USAGE.md)
- [eggNOG-mapper 3.0.0-beta6 release](https://github.com/eggnogdb/eggnog-mapper/releases/tag/v3.0.0-beta6)
- [eggNOG-mapper v2 paper](https://doi.org/10.1093/molbev/msab293)
- [Red palm weevil genome paper](https://doi.org/10.1038/s41598-021-89091-w)

Gene predictions decide where protein-coding genes occur in a genome and identifies their exon and intron structures. The resulting proteins still need functional annotations to describe what they may do. eggNOG-mapper searches sequences against the eggNOG database, identifies orthologs, and transfers available functional information to the query proteins. These annotations can include suggested gene names, Gene Ontology (GO) terms, enzyme classifications, KEGG orthologs, and protein families.

This tutorial uses **eggNOG-mapper 3.0.0-beta6** prerelease** and uses **eggNOG 7** databases to functionally annotate proteins from the **red palm weevil, *Rhynchophorus ferrugineus**. We will download the gene set, annotate its proteins, summarize the results, and connect those annotations back to the genome's GFF3 file.

**Note** eggNOG-mapper 3 is incompatible with the eggNOG 5 databases used by v2. Use a separate environment and database directory for this workflow. The beta label is part of the software version and should be retained when reporting the analysis.

| Step | Input | Output |
| --- | --- | --- |
| Acquire data | GenBank assembly accession | Genome FASTA, protein FASTA, and GFF3 |
| Inspect proteins | Predicted protein sequences | Sequence statistics and identifier checks |
| Run eggNOG-mapper | Protein FASTA and eggNOG databases | Orthology-based functional annotations |
| Summarize results | Annotation table and all input protein IDs | Annotation counts and a complete protein table |
| Connect to gene models | GFF3 and functional annotations | GFF3 with added functional attributes |

**This tutorial supplies commands, not measured eggNOG-mapper results.** Run the workflow to generate the counts for your installation and database release.

## How to run eggNOG-mapper

### Parameter considerations

| Parameter or input | Required? | Purpose |
| --- | --- | --- |
| `-i proteins.faa` | Required here | Supply predicted protein sequences. |
| `--itype proteins` | Explicitly set here | Interpret the input as amino acid sequences. |
| `-m diamond or mmseqs` | Explicitly set here | Use DIAMOND to find seed orthologs. |
| `-o output` | Required | Set the output filename prefix. |
| `--data_dir PATH` | Set here | Locate the matching eggNOG databases. |
| `--cpu 36` | Optional; set here | Match the CPU allocation on the HPC. |
| `--tax_scope auto` | Optional; explicitly set here | Use a per-seed taxonomic ceiling; eukaryotic seeds use Eukaryota in this release. |
| `--donor_pool closest` | Optional; explicitly set here | Use the first non-empty donor tier for each functional source. |
| `--report_dropped` | Optional; set here | Report dropped hits and the reasons for exclusion. |
| `--pfam_realign none` | Optional; explicitly set here | Transfer available Pfam annotations without direct domain realignment. |
| `--dmnd_block_size 2`, `--dmnd_index_chunks 4` | Optional; set here | Bound DIAMOND work blocks and split its index for a modest starting allocation. |
| `--resume` | Optional restart instruction | Resume an interrupted run using the same inputs, database, prefix, and settings. Must be removed if you want to restart from the beginning. |

### Install the software

Check to see what modules are already available on your HPC.

```bash
module avail eggnog seqkit python diamond mmseqs
```

Use a matching module when available. Otherwise, create a conda environment. If conda is not installed, see the [Miniconda installation instructions](https://www.anaconda.com/docs/getting-started/installation#linux).

```bash
#Load your HPC's conda module if needed; the module name may differ.
module load miniconda

conda create -n eggnogMapper3 \
  -c conda-forge -c bioconda --strict-channel-priority \
  python=3.11 pip git diamond seqkit wget mmseqs2

conda activate eggnogMapper3

git clone --branch v3.0.0-beta6 --depth 1 \
  https://github.com/eggnogdb/eggnog-mapper.git 00_software/eggnog-mapper

python -m pip install -e ./00_software/eggnog-mapper
```

Keep `00_software/eggnog-mapper` in place. DIAMOND is the only search engine needed for this protein workflow; MMseqs2, Prodigal, and HMMER are optional for other modes.

### Acquire sample data

We will use the primary pseudo-haplotype assembly from [Dias et al. (2021)](https://doi.org/10.1038/s41598-021-89091-w). The authors generated gene models using BRAKER v2.1.5 with RNA-seq and protein evidence, then removed five genes with internal stop codons before submitting the annotation to NCBI.

| Dataset property | Value |
| --- | --- |
| Species | *Rhynchophorus ferrugineus*, red palm weevil |
| Assembly accession | [GCA_014462685.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_014462685.1/) |
| Assembly name | ASM1446268v1 |
| Assembly size | Approximately 589 Mb |
| Structural annotation | BRAKER v2.1.5, followed by filtering for submission |
| Annotation source used here | Submitter-provided GenBank annotation |

This is a processed BRAKER-derived annotation, rather than an untouched BRAKER output directory. The study also performed functional annotation, but we will generate our own eggNOG-mapper results from the deposited proteins.

Download the matching genome, protein sequences, and GFF3 from the same assembly directory.

```bash
wget -P 01_Datasets https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/037/833/965/GCA_037833965.1_MpTak2_v7.1/GCA_037833965.1_MpTak2_v7.1_protein.faa.gz
wget -P 01_Datasets https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/037/833/965/GCA_037833965.1_MpTak2_v7.1/GCA_037833965.1_MpTak2_v7.1_genomic.gff.gz
wget -P 01_Datasets https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/037/833/965/GCA_037833965.1_MpTak2_v7.1/GCA_037833965.1_MpTak2_v7.1_genomic.fna.gz

gunzip 01_Datasets/*.gz
```

The genome FASTA provides context and is useful for downstream genome browsing. The input to eggNOG-mapper will be the **protein FASTA**. 

## Inspect the predicted proteins

```bash
seqkit stats -a 01_Datasets/weevil/GCA_037833965.1_MpTak2_v7.1_protein.faa

#Check for duplicate identifiers. No output is expected.
seqkit seq -n -i 01_Datasets/weevil/GCA_037833965.1_MpTak2_v7.1_protein.faa | sort | uniq -d
```

| file | format | type | num_seqs | sum_len | min_len | avg_len | max_len | Q1 | Q2 | Q3 | sum_gap | N50 | N50_num | Q20(%) | Q30(%) | AvgQual | GC(%) | sum_n |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 01_Datasets/weevil/GCA_037833965.1_MpTak2_v7.1_protein.faa | FASTA | Protein | 20,354 | 9,005,529 | 10 | 442.4 | 9,523 | 165 | 335 | 566 | 0 | 619 | 4,316 | 0 | 0 | 0 | 0 | 0 |

For this FASTA, the first whitespace-delimited value in each header is the protein accession used by eggNOG-mapper.

The deposited GFF3 contains different identifiers at different feature levels. For example, one model has the following relationships:

| Feature or attribute | Example identifier |
| --- | --- |
| Gene `ID` | `gene-MPTK2_Ug00010` | `Parent` | none | 
| mRNA `ID` | `rna-MPTK2_Ug00010` | `Parent` | `gene-MPTK2_Ug00010` |
| CDS `ID` | `cds-BFI43501.1` | `Parent` | `rna-MPTK2_Ug00010` |
| CDS `protein_id` | `BFI43501.1` | 

**Protein IDs and transcript IDs are different.** Joining the eggNOG-mapper results directly to the mRNA `ID` would miss these matches. We will use each CDS feature's `protein_id` and `Parent` attributes to recover the connection.

We will annotate all deposited proteins, including alternative isoforms. The number of proteins can therefore exceed the number of genes. Selecting the longest isoform is useful for some comparative analyses, but it would leave the other isoforms without independently generated annotations in this tutorial.

## Download the eggNOG databases

First check whether your HPC already provides databases compatible with eggNOG-mapper v3 and eggNOG 7. A shared database avoids downloading another large copy for each user. The v3 manual estimates approximately 45 GB for the installed core databases. Allow at least 150 GB free as a planning allocation for downloads, temporary files, and working data.

```bash
python software/eggnog-mapper/download_eggnog_data.py -y --release 3.0 --data_dir /90daydata/scinet_workshop2/remkv6/13_FunctionalAnnotation/02_eggnog_data >database_download.log 2>&1
```

The standard v3 download includes the annotation database, DIAMOND database, taxonomy, GO ontology, and prebuilt lookup caches. The downloader selects the server release `emapper-3.0/data/` and installs files into the local directory passed to `--data_dir`. MMseqs2 (`-M`) and Pfam realignment (`-P`) require optional downloads; neither is needed here. Database size, download speed, and cluster storage performance will affect setup time.

Verify the software installation using the small reference bundle before starting the full proteome:

```bash
emapper.py --selftest --cpu 2 > logs/selftest.log 2>&1
```

The self-test downloads its own small bundle and checks expected outputs. It is not an annotation of the weevil proteins. Only proceed after it completes successfully.

## Run eggNOG-mapper

Run inside a compute allocation with 36 CPUs. A starting allocation of 64 GB RAM is reasonable for planning this protein dataset, but monitor your job and adjust it for your installation. We set DIAMOND block size to 2 and index chunks to 4 as conservative starting settings for this allocation. Otherwise, v3 can tune these values using host RAM, which may exceed the memory assigned to a scheduled job. Monitor actual use and adjust these settings if necessary. 

```bash
mkdir -p tmp
echo "emapper.py   -i 01_Datasets/weevil/GCA_037833965.1_MpTak2_v7.1_protein.faa   --itype proteins   -m diamond   --cpu 36   --data_dir 02_eggnog_data/ --tax_scope auto   --donor_pool closest   --report_dropped   --pfam_realign none   --dmnd_block_size 2 --dmnd_index_chunks 4   --temp_dir tmp   --annot_batch_size 20  -o weevilOut --resume > weevil.emapper.log 2>&1" >emapperWeevil.sh 
```

DIAMOND searches for seed orthologs. eggNOG-mapper then uses orthology relationships and the annotation database to assign available functional information. 

The `closest` donor policy selects the first non-empty cascade tier separately for each functional source. The automatic ceiling is Eukaryota for eukaryotic seeds; it does not restrict donors specifically to insects. 

Review the log after the job finishes.

```bash
less weevil.emapper.log
```

If the run is interrupted, repeat the same command with `--resume` added. Use a new output prefix when changing databases or analysis settings so previous results are not reused accidentally.

## Expected files generated during annotation

| File | What it contains |
| --- | --- |
| `results/Rfer.emapper.hits` | Sequence-search hits generated during the search stage. |
| `results/Rfer.emapper.seed_orthologs` | Selected seed orthologs and associated match statistics. |
| `results/Rfer.emapper.annotations` | Main functional annotation table. |
| `results/Rfer.emapper.dropped` | Dropped hits and reasons, requested with `--report_dropped`; not a complete list of unmatched input proteins. |
| `logs/Rfer.emapper.log` | Progress messages, warnings, and run information. |

Additional files depend on the selected options. We have not requested Excel output, a full ortholog report, or direct Pfam realignment.

### Read the annotation table

```bash
#Show column names, followed by the first three annotation records.
awk '/^#query\t/ {print; next} !/^#/ && NF {print; n++; if(n==3) exit}' \
  results/Rfer.emapper.annotations
```

The v3.0.0-beta6 annotation table contains 22 columns, summarized below. A `-` indicates that an annotation was not assigned in that field.

| Column | Meaning |
| --- | --- |
| `query` | Protein ID from the input FASTA. |
| `seed_ortholog` | Selected eggNOG database sequence. |
| `evalue`, `score` | Sequence-match significance and score. |
| `eggNOG_OGs` | Assigned orthologous groups and their taxonomic levels. |
| `tax_ceiling` | Resolved taxonomic ceiling used for annotation transfer. |
| `farthest_donor_lineage` | Lineage of the most distant donor used. |
| `COG_category` | Broad functional category codes. |
| `Preferred_name` | Consensus name from donor annotations. |
| `GOs` | Transferred Gene Ontology terms. |
| `EC` | Enzyme Commission classifications. |
| `KEGG_ko` | KEGG Orthology identifiers. |
| `KEGG_Pathway`, `KEGG_Module`, `KEGG_Reaction`, `KEGG_rclass` | KEGG pathway, module, reaction, and reaction-class associations. |
| `BRITE`, `KEGG_TC` | KEGG functional hierarchies and transporter classifications. |
| `CAZy`, `BiGG_Reaction` | Carbohydrate-active enzyme families and BiGG reactions. |
| `PFAMs` | Pfam families transferred from orthologs in this run. |
| `annotation_confidence` | Positional confidence codes for the 13 functional fields. |

**The v2 `Description` and `max_annot_lvl` columns are absent in this v3 release.** Do not refer to fixed v2 column numbers when parsing these results. The merge script below reads column names.

`annotation_confidence` contains one character per field, in the order given by `## confidence field order:` in the file header: `h` means high, `m` medium, `l` low, and `-` no assignment. These codes describe donor cascade tiers, rather than measured probabilities or experimental validation. Keep the header legend with the original results.

Transferred Pfam assignments do not provide direct domain coordinates on the query proteins. Likewise, a KEGG pathway assignment does not establish pathway completeness or activity.

## Connect functional annotations to the gene models

The main annotation table is useful by itself, but a final genome annotation should also keep the relationship between protein functions and genomic coordinates. The script below creates an ID mapping, retains every input protein in a complete annotation table, summarizes annotation coverage, and adds selected eggNOG fields to the corresponding mRNA and CDS features.

All original GFF3 features, coordinates, phases, IDs, and parent relationships are retained. Existing `product` and `Name` values are preserved, and predicted functions are added as separate `eggnog_` attributes. Suggested names are not automatically promoted to official gene names.

We use an explicit merge because `protein_id` occurs on CDS features, while the mRNA features use separate transcript IDs. The script follows those relationships and preserves unmatched features. It also decodes the v3 confidence legend into a separate protein table.

Create the script from the project directory.

```bash
cat > scripts/merge_eggnog.py <<'PYTHON'
import csv
import sys
from pathlib import Path
from urllib.parse import quote, unquote

protein_file, gff_file, annotation_file, output_dir = sys.argv[1:]
out = Path(output_dir)
out.mkdir(parents=True, exist_ok=True)
proteins = [line[1:].split()[0] for line in open(protein_file) if line.startswith('>')]
assert len(proteins) == len(set(proteins)), 'Duplicate protein FASTA IDs'
protein_set = set(proteins)

def attrs(text):
    return {k: unquote(v) for item in text.split(';') if '=' in item
            for k, v in [item.split('=', 1)]}

mapping = set()
transcript_protein = {}
for line in open(gff_file):
    if line.startswith('##FASTA'):
        break
    if line.startswith('#') or not line.strip():
        continue
    fields = line.rstrip('\n').split('\t')
    if fields[2] != 'CDS':
        continue
    a = attrs(fields[8])
    pid = a.get('protein_id')
    if not pid:
        continue
    for parent in a.get('Parent', '').split(','):
        if parent:
            previous = transcript_protein.setdefault(parent, pid)
            assert previous == pid, f'Multiple proteins for {parent}'
            mapping.add((pid, parent, a.get('locus_tag', '-')))
assert protein_set <= {x[0] for x in mapping}, 'Some FASTA proteins lack GFF matches'

annotations = {}
header = None
confidence_order = None
for line in open(annotation_file):
    if line.startswith('## confidence field order:'):
        confidence_order = line.split(':', 1)[1].split()
    elif line.startswith('#query\t'):
        header = line.rstrip('\n').lstrip('#').split('\t')
    elif line.startswith('#') or not line.strip():
        continue
    else:
        assert header is not None, 'Missing eggNOG-mapper column header'
        values = line.rstrip('\n').split('\t')
        assert len(values) == len(header), 'Unexpected annotation column count'
        record = dict(zip(header, values))
        pid = record['query']
        assert pid in protein_set, f'Unexpected query: {pid}'
        assert pid not in annotations, f'Duplicate annotation: {pid}'
        annotations[pid] = record
assert header is not None, 'No annotation header found'
assert 'annotation_confidence' in header and 'tax_ceiling' in header, 'Expected v3 output'
assert confidence_order, 'Missing v3 confidence field-order legend'
codes = {'h': 'high', 'm': 'medium', 'l': 'low', '-': '-'}
with open(out / 'protein_annotation_confidence.tsv', 'w') as handle:
    writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
    writer.writerow(['protein_id'] + confidence_order)
    for pid in proteins:
        record = annotations.get(pid)
        if record is None:
            levels = ['-'] * len(confidence_order)
        else:
            compact = record['annotation_confidence']
            assert len(compact) == len(confidence_order), f'Invalid confidence for {pid}'
            levels = [codes[c] for c in compact]
        writer.writerow([pid] + levels)


with open(out / 'protein_to_gene.tsv', 'w') as handle:
    writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
    writer.writerow(['protein_id', 'transcript_id', 'locus_tag'])
    writer.writerows(sorted(mapping))
with open(out / 'all_proteins.annotations.tsv', 'w') as handle:
    writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
    writer.writerow(header)
    for pid in proteins:
        record = annotations.get(pid, {})
        writer.writerow([pid] + [record.get(k, '-') for k in header[1:]])

# Keep the original product and Name attributes; add predictions separately.
tags = {'seed_ortholog': 'eggnog_seed', 'tax_ceiling': 'eggnog_tax_ceiling',
        'farthest_donor_lineage': 'eggnog_donor_lineage',
        'annotation_confidence': 'eggnog_confidence',
        'Preferred_name': 'eggnog_preferred_name', 'GOs': 'eggnog_GO',
        'KEGG_ko': 'eggnog_KEGG_ko', 'EC': 'eggnog_EC', 'PFAMs': 'eggnog_PFAMs'}
with open(out / 'Rfer.eggnog.gff3', 'w') as handle:
    fasta = False
    for line in open(gff_file):
        if line.startswith('##FASTA'):
            fasta = True
        if fasta or line.startswith('#') or not line.strip():
            handle.write(line)
            continue
        fields = line.rstrip('\n').split('\t')
        a = attrs(fields[8])
        pid = a.get('protein_id') if fields[2] == 'CDS' else None
        if fields[2] == 'mRNA':
            pid = transcript_protein.get(a.get('ID'))
        record = annotations.get(pid, {})
        additions = [f'{tag}={quote(record[key], safe=":|,_-.")}'
                     for key, tag in tags.items() if record.get(key) not in (None, '', '-')]
        assert not set(tags.values()) & set(a), 'GFF already has eggnog attributes'
        if additions:
            fields[8] = fields[8].rstrip(';') + ';' + ';'.join(additions)
        handle.write('\t'.join(fields) + '\n')

def present(record, field):
    return record.get(field) not in (None, '', '-')

metrics = {'Input proteins': len(proteins),
           'Proteins with seed ortholog': sum(present(r, 'seed_ortholog') for r in annotations.values())}
for field in ['Preferred_name', 'GOs', 'KEGG_ko', 'EC', 'PFAMs']:
    metrics[f'Proteins with {field}'] = sum(present(r, field) for r in annotations.values())
with open(out / 'annotation_summary.tsv', 'w') as handle:
    handle.write('Metric\tCount\tPercent_of_input_proteins\n')
    for metric, count in metrics.items():
        pct = 100 * count / len(proteins) if proteins else 0
        handle.write(f'{metric}\t{count}\t{pct:.2f}\n')
print(f'Processed {len(proteins)} proteins; wrote {out / "annotation_summary.tsv"}')
PYTHON
```

Run the merge using the same protein FASTA used for the eggNOG-mapper search.

```bash
python scripts/merge_eggnog.py \
  data/Rfer.proteins.faa \
  data/Rfer.genes.gff3 \
  results/Rfer.emapper.annotations \
  final

cat final/annotation_summary.tsv
```

The script also requires the v3 confidence field-order legend. It stops if protein IDs are duplicated, if a FASTA protein cannot be connected to the GFF3, or if unexpected query identifiers occur in the annotation table. Retain the original eggNOG-mapper header comments; the script uses the `#query` header to identify columns by name.

### Final output files

| File | What it contains |
| --- | --- |
| `final/protein_to_gene.tsv` | Protein accessions connected to transcript IDs and gene locus tags. |
| `final/all_proteins.annotations.tsv` | One row per input protein, including proteins without annotation records. |
| `final/protein_annotation_confidence.tsv` | Decoded confidence tiers per protein and functional field. |
| `final/annotation_summary.tsv` | Counts and percentages for individual annotation fields. |
| `final/Rfer.eggnog.gff3` | Original gene models with added functional attributes on mRNA and CDS features. |

The complete protein table uses `-` for unavailable annotations. Its percentages use **all input proteins** as the denominator, rather than only proteins with hits. The summary counts proteins with at least one assignment in each field, not the total number of GO terms or domains. Alternative isoforms are counted separately.

### Check the final GFF3

Check that the number of each feature type remains the same after annotation.

```bash
for file in data/Rfer.genes.gff3 final/Rfer.eggnog.gff3; do
  echo "$file"
  awk -F '\t' '!/^#/ && NF==9 {count[$3]++} END {for (feature in count) print feature, count[feature]}' "$file" | sort
 done

#Show the first annotated mRNA or CDS feature.
awk -F '\t' '!/^#/ && $9 ~ /eggnog_seed=/ {print; exit}' final/Rfer.eggnog.gff3
```

Load `data/Rfer.genome.fna` and `final/Rfer.eggnog.gff3` into a genome browser such as [IGV](https://igv.org/doc/desktop/) to inspect individual gene models. The new attributes can help identify functions while browsing. They do not alter the structural gene predictions.

## Interpret the annotation results

A useful summary distinguishes proteins with a seed ortholog from proteins with specific functional information. Some proteins match conserved families whose functions remain poorly characterized. Others receive GO or KEGG assignments but no preferred name. Review the confidence fields and donor lineage alongside the assignments.

Proteins without assignments may be lineage-specific, rapidly evolving, short, incomplete, or absent from the reference database. Some may also represent incorrect gene predictions. An unannotated protein should not be removed solely because eggNOG-mapper did not assign a function.

For proteins central to your biological question, review sequence similarity, domain evidence, gene structure, and available expression support before making detailed functional claims. A preferred name is a starting hypothesis and may be too specific for the available evidence. This v3 release does not provide a free-text description column.

The compact `eggnog_confidence` attribute follows the field order recorded in the original annotation header. Use `final/protein_annotation_confidence.tsv` for decoded values.

The added GFF3 attributes provide a local analysis product suitable for browsing and downstream analysis. Repository submission may require additional formatting, accepted product names, and validation. Keep the original files and the provenance of the computational assignments.

## Troubleshooting

| Problem | What to check |
| --- | --- |
| Database not found or incompatible | Confirm `--data_dir`, the database download log, and that the v3 software uses the eggNOG 7 / emapper-3.0 database bundle. |
| Job ends without a complete annotation table | Review the job scheduler report and log for memory limits, time limits, or disk exhaustion. Resume with the same settings after resolving the cause. |
| Slow annotation stage | Check storage performance. If permitted, stage the compatible databases on node-local storage and point `--data_dir` there. |
| Protein IDs do not match the GFF3 | Confirm that both files came from the same assembly and annotation; inspect CDS `protein_id` values. |
| Few GO assignments | Check sequence quality, database coverage, taxonomic ceiling, donor selection, and confidence values. |
| Many proteins but fewer genes | Check alternative isoforms before interpreting this as gene duplication. |
| Merge script cannot find `#query` | Use the original `.emapper.annotations` file without removing its column header. |

## Record the analysis for reproducibility

Keep the software versions, database version information, download date, input checksums, command log, annotation table, and identifier mapping. The assembly accession alone does not fully specify an annotation analysis because annotations and reference databases can change independently of the genome sequence.

A methods description can follow this format once the analysis has been completed:

> Predicted proteins from the BRAKER-derived GenBank annotation of *Rhynchophorus ferrugineus* assembly GCA_014462685.1 were functionally annotated using eggNOG-mapper v3.0.0-beta6 with DIAMOND searches against eggNOG 7 databases [insert reported database version and download date]. Annotation transfer used the automatic per-seed taxonomic ceiling and closest donor pooling. DIAMOND block size was set to 2 and index chunks to 4. Pfam assignments were transferred without direct domain realignment. Functional annotations were linked to mRNA and CDS features using the protein identifiers and parent relationships in the corresponding GFF3 file.

Report annotation coverage using the generated summary, and specify that counts refer to proteins including alternative isoforms. Do not interpret these counts as unique genes unless you first summarize them through the protein-to-gene mapping.
