# South African Polony Outbreak: Genomic Analysis of Isolates

**HackBio Stage 1 Project**: WGS Microbes

**Author:** Adeyeye Daniel Oludayo


# Introduction  

In 2017 and 2018, South Africa experienced the largest recorded outbreak of a foodborne illness, with 978 confirmed cases and 183 deaths. Vulnerable groups including neonates, pregnant women, the elderly, and immunocompromised patients were most affected. Epidemiological investigations linked the outbreak to polony products from a processing facility in Polokwane. This project applies whole-genome sequencing (WGS) to confirm the pathogen identity, assess antimicrobial resistance, and detect virulence factors.  

## Objectives  

1. Confirm identity of outbreak isolates using BLAST.  
2. Detect antimicrobial resistance genes using abricate or similar tools.  
3. Summarize antimicrobial resistance profiles across isolates, highlighting prevalence and clinical implications.  
4. Recommend evidence-based antibiotics.    
5. Identify toxin genes to assess pathogenic potential.  



# Methods

This project utilized a combination of open-source bioinformatics tools for processing, assembly, and analysis of whole-genome sequencing data from outbreak-associated isolates. The workflow was divided into five main stages: **Data Preparation**, **Quality Control and Processing**, **De novo Assembly**, **Organism Identification via Blast** and **AMR and Virulence Gene Profiling**. Below, each step is described with the corresponding scripts.

---

## 1. Data Preparation

```bash
# Create project directory and navigate into it
mkdir project && cd project

# Download sequence data (original script contained >100 isolates)
wget https://raw.githubusercontent.com/HackBio-Internship/2025_project_collection/refs/heads/main/SA_Polony_100_download.sh

# Limit dataset to 50 isolates for testing
head -n 101 SA_Polony_100_download.sh > Polony_50_download.sh
bash Polony_50_download.sh

# Organize raw FASTQ reads into a dedicated folder
mkdir rawfiles
mv *.fastq.gz rawfiles/
```

## 2. Data Quality Control and Processing 
**Script: data_qcp.sh**
```bash
# Quality check of raw reads 
#!/bin/bash
mkdir qc report
fastqc rawfiles/*.fastq.gz -o qcreport 
# Aggregate QC results into a single report
multiqc qcreport/ -o multiqc_report      
```
**Script: trim.sh**
```bash
## Data trimming 
#!/bin/bash
mkdir -p qc_reads

# Loop through paired-end FASTQ files and run FASTP for trimming
for R1 in rawfiles/*_1.fastq.gz; do
    R2="${R1/_1.fastq.gz/_2.fastq.gz}"
    SAMPLE=$(basename "$R1" | cut -d'_' -f1)
    echo "Processing sample: $SAMPLE"
    fastp \
      -i "$R1" \                            
      -I "$R2" \                                  
      -o "qc_reads/${SAMPLE}_1.fastq.gz" \       
      -O "qc_reads/${SAMPLE}_2.fastq.gz" \  
      --html "qc_reads/${SAMPLE}_fastp.html"     
done
```

---
## 3. De novo Genome Assembly and Evaluation

High-quality reads were assembled into genomes using SPAdes, and assemblies were assessed using QUAST for quality metrics such as N50 and contig count.

Genome assembly with SPAdes (script: assembly.sh)

```bash
#!/bin/bash
mkdir assembly

for R1 in qc_reads/*_1.fastq.gz; do
    R2="${R1/_1.fastq.gz/_2.fastq.gz}"
    SAMPLE="${R1%%_*}"
    echo "Assembling sample: $SAMPLE"
    spades.py \
      -1 "$R1" \                              
      -2 "$R2" \                                 
      -o "/assembly/${SAMPLE}" \                  
      --phred-offset 33                           # Phred encoding quality score
done
```
Assembly evaluation with QUAST (script: quastreport.sh)

```bash
#!/bin/bash
mkdir -p quast_results

# Loop through each assembled sample
for sample in assembly/*; do
    if [ -f "$sample/contigs.fasta" ]; then
        sample_name=$(basename "$sample")
        echo "Running QUAST on $sample_name ..."
        quast.py "$sample/contigs.fasta" -o "quast_results/${sample_name}"
    fi
done
```

## 4. Organism Identification via Blast using Nt database
Script:blasttest.sh

```bash
#!/bin/bash
ASSEMBLY_DIR="./assembly"
BLAST_DIR="./blast"
mkdir -p "$BLAST_DIR"

REPRESENTATIVE_ASSEMBLY=$(find "$ASSEMBLY_DIR" -name "contigs.fasta" | head -1)

if [[ -z "$REPRESENTATIVE_ASSEMBLY" ]]; then
    echo "Error: No assemblies found. Run assembly script first."
    exit 1
fi

SAMPLE_NAME=$(basename $(dirname "$REPRESENTATIVE_ASSEMBLY"))
echo "Using representative sample: $SAMPLE_NAME"

# first contig for BLAST
head -n 200 "$REPRESENTATIVE_ASSEMBLY" > "$BLAST_DIR/representative_contig.fasta"

echo "Running BLAST against NCBI nt database (this may take a few minutes)..."
blastn \
    -query "$BLAST_DIR/representative_contig.fasta" \
    -db nt \
    -remote \
    -outfmt "6 std stitle" \
    -max_target_seqs 5 \
    -evalue 1e-50 \
    -out "$BLAST_DIR/blast_identification_results.tsv"

echo "BLAST complete. Top hits:"
echo "----------------------------------------"
awk -F'\t' '{printf "%-60s %-6s %-6s %-10s\n", $13, $3, $4, $11}' "$BLAST_DIR/blast_identification_results.tsv" | head -5
echo "------
```


## 5. AMR and Virulence Gene Profiling

To identify antimicrobial resistance (AMR) genes and virulence/toxin factors, Abricate was run on the assemblies against the CARD (AMR) and VFDB (virulence factor) databases.
Script: abricate_amr_toxin.sh

```bash
#!/bin/bash
mkdir -p AMR_test VFDB_test AMR_test/summary VFDB_test/summary

# Loop through assemblies 
for asm in $(find assembly/*/contigs.fasta | head -10); do
    sample=$(basename $(dirname "$asm"))
    echo "Processing $sample"

    # AMR gene identification using CARD database
    abricate --db card "$asm" > AMR_test/${sample}_amr.tab

    # Virulence gene identification using VFDB
    abricate --db vfdb "$asm" > VFDB_test/${sample}_vfdb.tab
done

echo "Generating summary tables using abricate --summary"

# Generate summary reports for AMR and virulence profiles
abricate --summary AMR_test/*.tab > AMR_test/summary/amr_summary.tsv
abricate --summary VFDB_test/*.tab > VFDB_test/summary/vfdb_summary.tsv

echo "Done! Summary tables created:"
echo "  - AMR (CARD): AMR_test/summary/amr_summary.tsv"
echo "  - Virulence (VFDB): VFDB_test/summary/vfdb_summary.tsv"
```
# Results

## Identification of Organism

To confirm the identity of the isolates, BLAST-based analysis of assembled contigs was performed against reference databases. The results showed 100% sequence identity matches to *Listeria monocytogenes* reference genomes across multiple contigs, providing strong evidence that the isolates are indeed *Listeria monocytogenes*.   

Here is the summary table of representative BLAST hits supporting the organism confirmation:

| Query Contig | Reference Genome Accession | % Identity | Subject Title (Organism + Strain) | Bit Score |
|--------------|----------------------------|------------|----------------------------------|-----------|
| NODE_1_length_261858_cov_51.103102 | CP196566.1 | 100 | Listeria monocytogenes strain BL91/023 chromosome, complete genome | 22050 |
| NODE_1_length_261858_cov_51.103102 | CP168832.1 | 100 | Listeria monocytogenes strain N23-0953 chromosome, complete genome | 22050 |
| NODE_1_length_261858_cov_51.103102 | CP096157.1 | 100 | Listeria monocytogenes strain FSL F6-0366 (H7858) chromosome, complete genome | 22050 |
| NODE_1_length_261858_cov_51.103102 | CP111150.1 | 100 | Listeria monocytogenes strain 19-02390 chromosome, complete genome | 22050 |
| NODE_1_length_261858_cov_51.103102 | CP115044.1 | 100 | Listeria monocytogenes strain MKELm224_2022 chromosome, complete genome | 22050 |
| NODE_1_length_181741_cov_49.689237 | CP196566.1 | 100 | Listeria monocytogenes strain BL91/023 chromosome, complete genome | 22050 |
| NODE_1_length_181741_cov_49.689237 | CP096157.1 | 100 | Listeria monocytogenes strain FSL F6-0366 (H7858) chromosome, complete genome | 22050 |
| NODE_1_length_181741_cov_49.689237 | CP110922.1 | 100 | Listeria monocytogenes strain 11-04869 chromosome, complete genome | 22050 |
| NODE_1_length_181741_cov_49.689237 | CP111150.1 | 100 | Listeria monocytogenes strain 19-02390 chromosome, complete genome | 22050 |
| NODE_1_length_181741_cov_49.689237 | CP115044.1 | 100 | Listeria monocytogenes strain MKELm224_2022 chromosome, complete genome | 22050 |


## Antimicrobial Resistance (AMR) Profiles

The table below summarizes the prevalence of key AMR genes detected across the isolates. Values represent the percentage of isolates carrying each gene, emphasizing conserved resistance determinants while the Resistance Implications column provides functional context of the AMR gene.

| AMR Gene | Prevalence (%) | Resistance Implications |
|----------|----------------|------------------------|
| FosX | 100 | Confers resistance to fosfomycin, an antibiotic that inhibits bacterial cell wall synthesis. FosX enzymatically inactivates fosfomycin by opening its epoxide ring. |
| mprF | 100 | Encodes multiple peptide resistance factor, which modifies membrane lipids with lysine residues, reducing binding of cationic antimicrobial peptides (CAMPs) such as human defensins and cathelicidins. This mechanism helps the bacteria evade host innate immunity. |
| lin | 100 | Confers resistance to lincosamides (e.g., clindamycin, lincomycin) by methylation of the 23S rRNA or via efflux mechanisms, preventing effective binding to the bacterial ribosome. |
| norB | 100 | Confers resistance to fluoroquinolones (e.g., ciprofloxacin, levofloxacin) via efflux pumps that export the antibiotic out of the bacterial cell, reducing intracellular concentrations and preventing DNA gyrase inhibition. |

---

### Interpretation

1. Highly conserved resistance genes: All four AMR genes are present in 100% of the isolates, indicating a uniform and robust resistance profile.  
2. Clinical and biological relevance:  
   FosX-mediated fosfomycin resistance could limit treatment options for infections.  
   mprF contributes to survival against host immune defenses by reducing susceptibility to CAMPs, which are crucial components of innate immunity.  
   lin and norB indicate resistance to commonly used antibiotics (lincosamides and fluoroquinolones), which has direct implications for therapeutic strategies.  
3. Surveillance and risk assessment: The presence of these conserved resistance determinants provides valuable information for epidemiological monitoring, risk assessment in food safety, and guiding antibiotic stewardship in clinical settings.


## Key Virulence Genes

The table below highlights the key virulence genes detected at 100% identity across all isolates. These genes are critical for pathogenesis, including adhesion, invasion, intracellular survival, and toxin production.

| Virulence Gene | Function / Biological Implications |
|----------------|-----------------------------------|
| bsh | Bile salt hydrolase; supports survival in the intestinal tract by detoxifying bile acids. |
| clpC | ATP-dependent protease; involved in stress response and virulence regulation. |
| clpP | Protease subunit; contributes to protein turnover and virulence factor regulation. |
| fbpA | Fibronectin-binding protein; mediates adherence to host tissues. |
| hly | Listeriolysin O; pore-forming toxin critical for phagosomal escape. |
| hpt | Hexose phosphate transporter; supports intracellular growth. |
| inlC | Internalin C; enhances cell-to-cell spread and immune modulation. |
| lap | Listeria adhesion protein; contributes to attachment to intestinal epithelium. |
| lapB | Listeria adhesion protein B; additional factor for adhesion and colonization. |
| llsA | Listeriolysin S component; contributes to cytotoxicity and interbacterial competition. |
| llsB | Listeriolysin S component; part of the toxin operon. |
| llsD | Listeriolysin S component; supports cytotoxic activity. |
| llsP | Listeriolysin S operon regulator/protein; ensures proper expression of lls toxins. |
| lntA | Nuclear targeting protein; modulates host immune responses. |
| lpeA | Lipoprotein; contributes to virulence and cell envelope integrity. |
| lplA1 | Lipoprotein ligase; important for protein modification and virulence. |
| lspA | Signal peptidase; processes secreted virulence factors. |
| mpl | Metalloprotease; activates phospholipase B, supporting intracellular survival. |
| oatA | Peptidoglycan O-acetyltransferase; enhances resistance to host lysozyme. |
| pdgA | Peptidoglycan deacetylase; protects against host immune defenses. |
| plcA | Phosphatidylinositol-specific phospholipase C; assists vacuole escape. |
| prfA | Positive regulatory factor A; master regulator of virulence genes. |
| prsA2 | Chaperone protein; facilitates proper folding of secreted virulence factors. |
| vip | Virulence-associated protein; contributes to pathogenicity and survival in host tissues. |

---

# Discussion, Conclusion, and References

## Discussion

**Evidence-based Antibiotic Recommendations**  
The genomic analysis of the isolates revealed resistance to fosfomycin *(FosX)*, lincosamides *(lin)*, and fluoroquinolones *(norB)*. These resistance mechanisms render some commonly used antibiotics ineffective, which has important implications for treatment.  

- **Recommended therapy:** High-dose ampicillin combined with gentamicin to achieve synergistic bactericidal activity.  
- **Alternatives for penicillin-allergic patients:** TMP-SMX (Trimethoprim-Sulfamethoxazole); vancomycin or linezolid may be considered in severe cases.  
- **Avoid:** Cephalosporins, clindamycin, and fluoroquinolones due to documented resistance.  

**Virulence Implications**  
The isolates carry a wide array of virulence genes including *hly, plcA, inlC, lap, lapB, fbpA*, and *prfA*, suggesting high pathogenic potential.  

- *hly* and *plcA* enable phagosomal escape, allowing intracellular survival.  
- Internalins *(inlC)* and adhesion proteins (lap, lapB, fbpA) facilitate tissue invasion and intercellular spread.  
- *prfA* acts as a master regulator, controlling expression of multiple virulence factors.  
- Additional factors like *clpC, clpP, fbpA*, and *bsh* support stress response, colonization, and survival in hostile environments such as the intestinal tract.  

**Public Health Impact**  
The combination of multidrug resistance and potent virulence factors poses a serious threat to vulnerable populations such as neonates, pregnant women, the elderly, and immunocompromised individuals.  

- MDR profiles limit empiric antibiotic options, emphasizing the need for guided therapy.  
- Strict food safety measures, including proper processing, refrigeration, and monitoring of ready-to-eat meats, are essential to prevent outbreaks.  
- Routine surveillance of food products, environmental sources, and clinical isolates is necessary to identify outbreaks early.  
- Antibiotic stewardship in both clinical and agricultural settings is critical to reduce the development and spread of resistance.  

---

## Conclusion

- The genomic investigation confirms the isolate is multi-drug resistant *Listeria monocytogenes*, carrying multiple virulence determinants.  
- Standard therapy with ampicillin + gentamicin remains effective, while TMP-SMX can be used for patients with allergies.  
- Resistance to fosfomycin, clindamycin, and fluoroquinolones underscores the importance of guided antibiotic use.  
- Public health measures including enhanced surveillance, strict food safety protocols, and responsible antibiotic practices are essential to prevent future outbreaks.  

---

## References
1. Centers for Disease Control and Prevention. (2024, August 2). About Listeria infection. U.S. Department of Health & Human Services. https://www.cdc.gov/listeria/about/index.html
2. Kayode, A. J., Semerjian, L., Osaili, T., Olapade, O., & Okoh, A. I. (2021). Occurrence of multidrug-resistant Listeria monocytogenes in environmental waters: A menace of environmental and public health concern. Frontiers in Environmental Science, 9, Article 737435. https://doi.org/10.3389/fenvs.2021.737435
3. Sołtysiuk, M., Przyborowska, P., Wiszniewska-Łaszczych, A., & Tobolski, D. (2025). Prevalence and antimicrobial resistance profile of Listeria spp. isolated from raw fish. BMC Veterinary Research, 21(1), 333. https://doi.org/10.1186/s12917-025-04792-y
4. Zhang, Y., Dong, S., Chen, H., Chen, J., Zhang, J., Zhang, Z., Yang, Y., Xu, Z., Zhan, L., & Mei, L. (2019). Prevalence, genotypic characteristics and antibiotic resistance of Listeria monocytogenes from retail foods in bulk in Zhejiang Province, China. Frontiers in Microbiology, 10. https://doi.org/10.3389/fmicb.2019.01710 




