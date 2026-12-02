# **Tutorial para el filtro y alineamiento de lecturas** 

Bioinformática y análisis genómicos reproducibles

Joaquín Torres N.

Profesor:

- Ricardo Verdugo


18/11/2026



---

## Flujo de trabajo

1. Filtrado de lecturas

Muestra utilizada previemnte para analisis de calidad es **S14**

- Cargar modulo
```
module load BBMap
```
- Eliminación de adaptadores
```
bbduk.sh -Xmx2g threads=1 \
in1=../181004_curso_calidad_datos_NGS/fastq_raw/S14_R1.fastq.gz \
in2=../181004_curso_calidad_datos_NGS/fastq_raw/S14_R2.fastq.gz \
out1=S14_R1_filter1.fastq.gz \
out2=S14_R2_filter1.fastq.gz \
ref=~/resources/bbmap/adapters.fa tpe tbo
```

Input is being processed as paired
Started output streams:	0.039 seconds.
Processing time:   		1.055 seconds.

Input:                  	20418 reads 		5124918 bases.
Contaminants:           	3624 reads (17.75%) 	909624 bases (17.75%)
Trimmed by overlap:     	6688 reads (32.76%) 	108236 bases (2.11%)
Total Removed:          	3624 reads (17.75%) 	1017860 bases (19.86%)
Result:                 	16794 reads (82.25%) 	4107058 bases (80.14%)

Time:                         	1.166 seconds.
Reads Processed:       20418 	17.52k reads/sec
Bases Processed:       5124k 	4.40m bases/sec




2. ELiminar lectura fago Phi 

```
bbduk.sh -Xmx2g threads=1 ow=t \
in1=S14_R1_filter1.fastq.gz \
in2=S14_R2_filter1.fastq.gz \
out1=S14_R1_filter2.fastq.gz \
out2=S14_R2_filter2.fastq.gz \
ref=~/resources/bbmap/phix174_ill.ref.fa.gz
```

Input is being processed as paired
Started output streams:	0.014 seconds.
Processing time:   		0.422 seconds.

Input:                  	16794 reads 		4107058 bases.
Contaminants:           	0 reads (0.00%) 	0 bases (0.00%)
Total Removed:          	0 reads (0.00%) 	0 bases (0.00%)
Result:                 	16794 reads (100.00%) 	4107058 bases (100.00%)


3. Filtrado por la calidad de lecturas

```
bbduk.sh -Xmx2g threads=1 ow=t \
in1=S14_R1_filter2.fastq.gz \
in2=S14_R2_filter2.fastq.gz \
out1=S14_R1_filter3.fastq.gz \
out2=S14_R2_filter3.fastq.gz \
qtrim=w trimq=20 minlength=30 minavgquality=20
```

Input is being processed as paired
Started output streams:	0.024 seconds.
Processing time:   		0.318 seconds.

Input:                  	16794 reads 		4107058 bases.
QTrimmed:               	5316 reads (31.65%) 	336104 bases (8.18%)
Low quality discards:   	0 reads (0.00%) 	0 bases (0.00%)
Total Removed:          	394 reads (2.35%) 	336104 bases (8.18%)
Result:                 	16400 reads (97.65%) 	3770954 bases (91.82%)


2. 1 Alineamiento de lectura

### Pregunta 1: Realizar el alineamiento contra el genoma humano hg19 de las lecturas R1 y R2 del paciente seleccionado para la tarea de control de calidad de lecturas de secuencia.

BWA a través de 3 algoritmos donde mapea secuencias contra un genoma de referencia.
Se alinea lecturas filtradas con genoma de referencia **hg19**

```
bwa mem -t 4 -M /datos/reference/genomes/hg19_reference/hg19.fasta \
S14_R1_filter3.fastq.gz \
S14_R2_filter3.fastq.gz \
> S14.sam
```

**Se crea archivo s14.sam**


### Pregunta 2: Utilizando una línea de comando, encuentre la primera lectura en el archivo SAM que contenga bases enmascaradas (secuencias suavizadas por soft-clipping)

```
awk '$1 !~ /^@/ && $6 ~ /S/ {print; exit}' S14.sam
```

```
M03564:2:000000000-D29D3:1:1101:14209:1481	83	chr19	13051029	60	225M3S	=	13051029	-225	GCCCCCGCTCACCTTCTTCCTTCTTCAGGATGATGAGTTTACACACCTGTACACACTGATTGTGCGGCCAGACAACACCTATGAGGTGAAGATTGACAACAGCCAGGTGGAGTCCGGCTCCTTGGAAGACGATTGGGACTTCCTGCCACCCAAGAAGATAAAGGATCCTGATGCTTCAAAACCGGAAGACTGGGATGAGCGGGCCAAGATCGATGATCCCACAGAACT	FFFFGGGGGFFGFGGGFGGGGGGGFGGFGHHGHHGHFGHHHGHG;HHHHHHHHHHHHGHHCCCEGHHFHHHHHGHHGHHHHEHHHGBHHHHHHHHHHHHGHGHGHHHHGHGGGGGGHGHGHHHHHGHHHGHHHHHHHHHHGGGHHGGFHHHHHHHHHHHHHHHHHHHHHHHHHHHGHGGGEGGHHHHHHHHEHFHGGGFGHHHHHHGGGGGGGGGGCCFFFFFCCBA?	NM:i:0	MD:Z:225	MC:Z:225M3S	AS:i:225XS:i:0
```

### Pregunta 3: Muestre el registros de la lecturas en el archivo SAM e identifique y explique el código CIGAR de esa lectura.

5 primeras lecturas alineadas

```
M03564:2:000000000-D29D3:1:1101:16533:1468	81	chr11	118376322	60	251M	=	118376009	-564	CCCTCTAGTACCCCTTCAAACATTGCCCCTTCTGATGTGGTTTCTAATATGACATTGATTAACTTCACACCCTCCCAGCTTCCTAATCATCCAAGTCTGTTAGATTTGGGGTCACTTAATACTTCATCTCACCGAACTGTCCCCAACATCATAAAAAGATCTAAATCTAGCATCATGTATTTTGAACCGGCACCCCTGTTACCACAGAGTGTGGGAGGAACTGCTGCCACAGCGGCAGGCACATCAACAAT	DFBFFBBBA.ADFBBBFFBCFBGBGGG?GGFF9GGEEC.EFHBGFHHHHHHHHFFHFCFHHDHHGGFCC?GFCCHHHHGHHGHHHHHGHHHFGFGFHGFEHFHFGGGGGHHHHHDDHHHGGFHHHGHHFEGFFFHHGGCGGGHHGFHHHHHHHHGGBHDGHFFHGHGHHGHFHHHHHHHFFGEGGGGGHFEA0F1HHFFHGHHHHHHHGGHHGFHGHEFDHGGGHHGHGGGGGGGGGGGFFFB5FFBBBBB	NM:i:0	MD:Z:251	MC:Z:158M	AS:i:251	XS:i:0
M03564:2:000000000-D29D3:1:1101:16533:1468	161	chr11	118376009	60	158M	=	118376322	564	TACCACAGGACTAAATCCAAGCTTGCCAACTTCTCAATCTTTGTTCCCTTCTGCTAGCAAAGGATTGCTACCCATGTCTCATCACCAGCACTTACATTCCTTCCCTGCAGCTACTCAAAGTAGTTTCCCACCAAACATCAGCAATCCTCCTTCAGGCC	AAAAAFAFAFAFGEGGG1GEFCFH0FFDCAFGHHCHHHHGHHGGGD2BFFCDEDGGFGHEFHGC1ECEGEHFFGFFGHFFHFBGHBGEHGHHHFFEEGFGHHHGHFHHHHHFBFFH1F1B@DEBF2B2BFAEF/FHFHHF1BGF1FGFHHHGHHDHB<	NM:i:0	MD:Z:158	MC:Z:251M	AS:i:158	XS:i:20
M03564:2:000000000-D29D3:1:1101:14209:1481	83	chr19	13051029	60	225M3S	=	13051029	-225	GCCCCCGCTCACCTTCTTCCTTCTTCAGGATGATGAGTTTACACACCTGTACACACTGATTGTGCGGCCAGACAACACCTATGAGGTGAAGATTGACAACAGCCAGGTGGAGTCCGGCTCCTTGGAAGACGATTGGGACTTCCTGCCACCCAAGAAGATAAAGGATCCTGATGCTTCAAAACCGGAAGACTGGGATGAGCGGGCCAAGATCGATGATCCCACAGAACT	FFFFGGGGGFFGFGGGFGGGGGGGFGGFGHHGHHGHFGHHHGHG;HHHHHHHHHHHHGHHCCCEGHHFHHHHHGHHGHHHHEHHHGBHHHHHHHHHHHHGHGHGHHHHGHGGGGGGHGHGHHHHHGHHHGHHHHHHHHHHGGGHHGGFHHHHHHHHHHHHHHHHHHHHHHHHHHHGHGGGEGGHHHHHHHHEHFHGGGFGHHHHHHGGGGGGGGGGCCFFFFFCCBA?	NM:i:0	MD:Z:225	MC:Z:225M3S	AS:i:225	XS:i:0
M03564:2:000000000-D29D3:1:1101:14209:1481	163	chr19	13051029	60	225M3S	=	13051029	225	GCCCCCGCTCACCTTCTTCCTTCTTCAGGATGATGAGTTTACACACCTGTACACACTGATTGTGCGGCCAGACAACACCTATGAGGTGAAGATTGACAACAGCCAGGTGGAGTCCGGCTCCTTGGAAGACGATTGGGACTTCCTGCCACCCAAGAAGATAAAGGATCCTGATGCTTCAAAACCGGAAGACTGGGATGAGCGGGCCAAGATCGATGATCCCACAGAACT	>AABCCCDCCCFGGGGGGGGGGHHHHHHHGHHHHHHHHHHHHHHHGGHHHHHHHHGHHEHHHHHHGGGGGHHGHHHHGGHHHHHGGHHHFHHHHHHGHHGEHFHHHGGFGHHHGGDCG/CFHHGHHHHGHGGGHGHHHGFHGGHFHGHFFGFEHCGF1<GGFBGGGGFFHHFHHFGHEFFFFACGGGGHHHBCGFFGF0C-??ABFGE.BFEFFEFFFFFFF?.FBFB	NM:i:0	MD:Z:225	MC:Z:225M3S	AS:i:225	XS:i:0
M03564:2:000000000-D29D3:1:1101:16422:1536	81	chr11	118375646	60	251M	=	118375393	-504	TTCAGTAGAGCAAGGTCATGGCAACAATCAGGATTTAACTAGGAACAGTAGCACCCCTGGCCTTCAGGTACCTGTTTCCCCAACTGTTCCCATCCAGAACCAGAAGTATGTGCCCAATTCTACTGATAGTCCTGGCCCGTCTCAGATTTCCAATGCAGCTGTCCAGACCACTCCACCCCACCTGAAGCCAGCCACTGAGAAACTCATAGTTGTTAACCAGAACATGCAGCCACTTTATGTTCTCCAAACTC	FFFFFFFFFFGGGGGGFFGFGGGGGGGFFFGGGFGGGGGGGGGGGGGGHHGDDGGHHHHHHGHHHHHHHDHHGHHGFGGHHHGHHGHHHGHHHHHHHHHHHHHHHHHHHGHHHHHHHHHHHGHHHHHHHHHHGGGGGGHHHHHHHHHHHHHHHHHHHHGHHHHHHHHGHHHHGEEGGGGGHHHHHHGGGHGHIIHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHHGGHGGGGGGGGGGGFFFFCFFBBBAB	NM:i:0	MD:Z:251	MC:Z:221M	AS:i:251	XS:i:0
```

**Codigo CIGAR: 225M3S**
En esta lectura significa que hay un match perfecto de 225 bases de la lectura, seguido por 3 bases que fueron sometidas a soft-clipping


2. 2 Convertir el archivo .sam a .bam 
Con el fin de disminuir el tamaño del archivo se pasa formato .sam a . bam
```
java -jar /opt/picard/picard-2.25.2/picard.jar SamFormatConverter -I S14.sam -O S14.bam
```


2. 3 Ordenar las elcturas alineadas por posicion
Se reorganizan las lecturas alineadas por genoma y coordenada genómica
```
java -jar /opt/picard/picard-2.25.2/picard.jar SortSam -I S14.bam -O S14_sorted.bam -SO coordinate
```
Ejemplo primeros 10 alineamientos, se parte en cromosoma 1, POS 43803490
```
M03564:2:000000000-D29D3:1:1101:13274:15909	99	chr1	43803490	60	251M	=	43803531	274	GGCTAAGGCAGGCACACAGTGGCGGAGAAGATGCCCTCCTGGGCCCTCTTCATGGTCACCTCCTGCCTCCTCCTGGCCCCTCAAAACCTGGCCCAAGTCAGCAGCCAAGGTGAGGTGCACAGAGGGTGGAGATCACCTATGCCCAGGAAGAGGGAGCCCTGGGAGGTGATGCAGGGCCCCGGGAGGGGAGGTAGAGTAAGAGGCTCTCCTGCTGGTCCCCTCCCCTTCCACATAAACATGCCTGGGAGGAC	CCCCCFFFFFBBGGGGGGGGGGGGGGGGHHHHHGHHHHGHHHGHHGHHHHHFFHHHHHHHHHHHHHHHHHHHHHHHGHHGHGGHHHHGHHHFHHGHGHHFHHHGHHGHGGFGHHHHHHHHFFGHGG?FDHHHHHHHHFHGHFHHHEGHHFHFHGGDDGGCGHGHGG.CGHHHHHHGGGGGCGGCGGGGBAF.BFFFFFFFFBE?.AFFFEFFFEFFFFFFFFFFFBFFFBF0FFFFFFFBFFFFFF.ECDE	MC:Z:233M	MD:Z:251	NM:i:0	AS:i:251	XS:i:21
M03564:2:000000000-D29D3:1:1101:17897:14623	99	chr1	43803490	60	251M	=	43803542	274	GGCTAAGGCAGGCACACAGTGGCGGAGAAGATGCCCTCCTGGGCCCTCTTCATGGTCACCTCCTGCCTCCTCCTGGCCCCTCAAAACCTGGCCCAAGTCAGCAGCCAAGGTGAGGTGCACAGAGGGTGGAGATCACCTATGCCCAGGAAGAGGGAGCCCTGGGAGGTGATGCAGGGCCCCGGGAGGGGAGGTAGAGTAAGAGGCTCTCCTGCTGGTCCCCTCCCCTTCCACATAAACATGCCTGGGAGGAC	DDDDDFFFFFDDGGGGGGGGGGGGGFGGHHHHHHHHHHGHHHGGHGHHHHHHHHHHHHGHHHHHHHHHHHHHHHHHHHHGHGHHHHGGHHHHHHGHGHHGHHHHHHGHHGFGHHHCHHFHHGGHGGCGGEHFFHHHHHHHHHHHGHGHHFG>GGDADGGHHHGHGGAHFFHGHHHGGGGGGGGFGGGGDFF<FFFF<FFFFFF?FFFFFFFFFFF:BFFFFFFFFBFFFFFFFFFFFFFFBFFFFF?EF?A	MC:Z:222M	MD:Z:251	NM:i:0	AS:i:251	XS:i:21
M03564:2:000000000-D29D3:1:1101:20331:2474	99	chr1	43803490	60	251M	=	43803513	274	GGCTAAGGCAGGCACACAGTGGCGGAGAAGATGCCCTCCTGGGCCCTCTTCATGGTCACCTCCTGCCTCCTCCTGGCCCCTCAAAACCTGGCCCAAGTCAGCAGCCAAGGTGAGGTGCACAGAGGGTGGAGATCACCTATGCCCAGGAAGAGGGAGCCCTGGGAGGTGATGCAGGGCCCCGGGAGGGGAGGTAGAGTAAGAGGCTCTCCTGCTGGTCCCCTCCCCTTCCACATAAACATGCCTGGGAGGAC	BBBBBFFFFFBBGGGGGGGGGFGGCFGGHHHHGHHHGHGGHHGHHGGHGHHHHHHFHHHHHHHEGHHHHHHHHHGHHHHGHGHHHHHGHHHHHHGHFGGFGHGFHHHHHGBGFHHFGHHHHGHGGG?FGGHGGHHGHHHHFHHHHGGHHGHGAEGFDGGHHHGGGGAGFCGHGEHGDGGCBGGGGGGGGFFAFFFFBFFFFFFBEFFFFFFFFFF/BFFFFFFFFBFFFFFBFFFFFFF/9B;BFFFEFFE	MC:Z:251M	MD:Z:251	NM:i:0	AS:i:251	XS:i:21
```

2. 4 Añadir el campo Readgroup al archivo bam

```
java -jar /opt/picard/picard-2.25.2/picard.jar AddOrReplaceReadGroups -I S14_sorted.bam -O S14_sorted_RG.bam -ID sample -LB Paired-end -PL Illumina -PU Unknown -SM sample
```

2. 5 Indexar el alineamiento

Cargar modulo

```
module load samtools

samtools index S14_sorted_RG.bam
```

Se creo el archivo S14_sorted_RG.bai. Permite acceder a la coordinada genomica sin tener que recorer el archivo .bam. Util para los siguientes pasos de llamado de variantes en HaploTypeCaller.

2. 6 Generar un reporte de calidad
```
qualimap bamqc -bam S14_sorted_RG.bam -gff ~/181004_curso_calidad_datos_NGS/regiones_blanco.bed -outdir ./S14_sorted_RG
```


**Reporte tecnico**


Principales elementos a analizar:
- Eficiencia de mapeo
- Cobertura del alineamiento
- Evaluación clipping
- Calidad alineamiento (Mapping quality)

**Anexo 1: Desglose de reprote técnico con todos los datos entregados**


### Pregunta 4:  Seleccionar 4 figuras que a su juicio sean las más informativas sobre la calidad de los datos y del ensamble.

A. Coverage across reference: En esta figura se refleja cobertura de la lecturas filtradas en comparación al genoma de ferencia. Se puede apreciar que no es continua, sino que se observan peaks los cuales hacen referecnai a determiandas secuencias del genoma que fueron mapeadas. Se puede apreciar variaciones en la cobertura de las posiciones mapeadas. 
![Figura 1: Coverage across reference](Figura1.png)

B. Coverage histogram: En este histograma se representa la cobertura alcanzada en las distitnas posiciones genpomicas. Se observa un número importante de las localizaciones genomicas no recibieron ningun mapeo de lectura (Coverage 0). Gran parte de las posiciones genomicas poseen una profundidad entre 10X y 79X. L aperdida de amplicones observado puede deberse a problemas en la secuencia de DNA, principalmente un aposible degradación de ese, lo que no pemrite el mapeo en ciertas regiones. 
![Figura 2: Coverage histogram](Figura2.png)

C. Mapped Reads Clipping Profile: En esta figura se observa el porcentaje de bases recortadas post aplicación de filtros. Se observa un % de clipping cercano al 0% entre las bases 20-220 y aumenta de forma minima (<5%) en las posicione iniciales (0-20) y finales (220-250). 
![Figura 3: Mapped Reads Clipping Profile](Figura3.png)

D. Mapping Quality Across Reference: Se muestra la distribución de la calidad de alineamiento (Mapping quality) a lo largo de la coordenada genómica acumulada para las lecturas ubicadas dentro de las regiones blanco de S14_sorted_RG.bam. Se evidencia una alta calidad de mapeo (60). ESto indica que en las secuencias mapeadas existe una muy baja ambiguedad en el alinemiento, dando casi por seguro que el mapeo de la lectura en el genoma de referencia esta correctamente ubicado. Esto es muy relevante para hacer el análisis de SNPs e INDELS puesto qye le da una mayor robustez a la presencia de dicchas variaciones en caso de ser encontradas.
![Figura 4: Mapping Quality Across Reference](Figura4.png)

## Conclusión filtro y alineamiento de lecturas
El tutorial de alineamiento de secuencias aplicado a la muestra S14, seleccionada en tutoriales rpevios, permitió depurar eficientemente las lecturas crudas, conservando 16.400 pares de lecturas de alta calidad tras la eliminación de adaptadores y el filtrado por calidad, logrando un alineamiento altamente específico contra el genoma de referencia hg19 (99,97 % de lecturas mapeadas). Los indicadores de calidad del alineamiento, sustentados principalemente por la profundidad y calidad de mapeo de las lecturas confirman que los datos poseen la robustez necesaria para ejecutar el llamado de variantes. Es importante destacr que un % no menor de regiones genomicas no recibieron ningun mapeo de lecturas, lo que debe ser analizado al momento de buscar variantes, puesto que la perdida de infiormación de estas zonas podría llevar a la no detección de variantes que podrían ser de relevancia para el paciente (falsos negativos). Respecto al flujograma de trabajo se presentó como principal problema el uso de Qualimap puesto que se requirio el uso de versiones pasadas instaladas en el servidor para la realización del reporte técnico e imagenes derivadas de este. 





# **Tutorial para el llamado de variantes**

Usamos el programa Genome Analysis Toolkit (GATK) para el procesamiento en las siguientes etapas

1. Recalibración de calidades de bases (Q) en lecturas
Se comienza del archivo S14_sorted_RG.bam formado del tutorial de alinemiento de secuencias
```
java -jar /opt/GenomeAnalysisTK-3.7-0/GenomeAnalysisTK.jar -T BaseRecalibrator -R /datos/reference/genomes/hg19_reference/hg19.fasta -I S14_sorted_RG.bam -knownSites /datos/reference/genomes/hg19_reference/dbSNP_hg19.vcf -o S14_recall_data.table
```
Esto crea un archivo "muestra_recall_data.table" que contienen los datos de covarianza que se utilizarán en el paso posterior.

2. Aplicar la recalibracion a los datos de secuencia
```
java -jar /opt/GenomeAnalysisTK-3.7-0/GenomeAnalysisTK.jar -T PrintReads -R  /datos/reference/genomes/hg19_reference/hg19.fasta -I S14_sorted_RG.bam --BQSR S14_recall_data.table -o S14_recall_reads.bam
```
Este comando reescribe las puntuaciones de calidad Phred de cada nucleótido aplicando el modelo de corrección guardado previamente en S14_recall_data.table, generando un nuevo archivo BAM (S14_recall_reads.bam) listo para el llamado de variantes.

3. Llamado de variantes

3.1 Uso de HaplotypeCaller 

**solo cromosoma 19**
```
java -jar /opt/GenomeAnalysisTK-3.7-0/GenomeAnalysisTK.jar -T HaplotypeCaller -R /datos/reference/genomes/hg19_reference/hg19.fasta -I S14_recall_reads.bam --dbsnp /datos/reference/genomes/hg19_reference/dbSNP_hg19.vcf -stand_call_conf 30 -L "chr19" -o S14_raw_variants.vcf
```

**todo el genoma**
```
java -jar /opt/GenomeAnalysisTK-3.7-0/GenomeAnalysisTK.jar -T HaplotypeCaller -R /datos/reference/genomes/hg19_reference/hg19.fasta -I S14_recall_reads.bam --dbsnp /datos/reference/genomes/hg19_reference/dbSNP_hg19.vcf -stand_call_conf 30 -o S14_raw_variants.vcf
```
- Este comando ejecuta la herramienta HaplotypeCaller de GATK para detectar variantes genéticas (SNPs e indels), guardando las variantes candidatas sin filtrar en un archivo VCF.

4. Aplicar filtro a las variantes.

4.1 Extraer SNPS
```
java -jar /opt/GenomeAnalysisTK-3.7-0/GenomeAnalysisTK.jar -T SelectVariants -R /datos/reference/genomes/hg19_reference/hg19.fasta -V S14_raw_variants.vcf -selectType SNP -o S14_RAW_SNP.vcf

4.2 Filtrar SNPs
```
java -jar /opt/GenomeAnalysisTK-3.7-0/GenomeAnalysisTK.jar -T VariantFiltration -R /datos/reference/genomes/hg19_reference/hg19.fasta -V S14_RAW_SNP.vcf --filterExpression "DP <10" --filterName "FILTER" -o S14_FILTERED_SNP.vcf

4.3 EXtraer Indels
```
java -jar /opt/GenomeAnalysisTK-3.7-0/GenomeAnalysisTK.jar -T SelectVariants -R /datos/reference/genomes/hg19_reference/hg19.fasta -V S14_raw_variants.vcf -selectType INDEL -o S14_RAW_INDEL.vcf
```

4.4 Filtrar Indels

```
java -jar /opt/GenomeAnalysisTK-3.7-0/GenomeAnalysisTK.jar -T VariantFiltration -R /datos/reference/genomes/hg19_reference/hg19.fasta -V S14_RAW_INDEL.vcf --filterExpression "DP <10" --filterName "FILTER" -o S14_FILTERED_INDEL.vcf
```

4.5 Combinar vcf filtrados
```
java -jar /opt/GenomeAnalysisTK-3.7-0/GenomeAnalysisTK.jar -T CombineVariants -R /datos/reference/genomes/hg19_reference/hg19.fasta --variant:foo S14_FILTERED_SNP.vcf --variant:bar S14_FILTERED_INDEL.vcf -o S14_FILTER_VARIANTS.vcf -genotypeMergeOptions PRIORITIZE -priority foo,bar
```


### Tarea pregunta 2:

Tamaño de las regiones blanco (Qualimap): 91120 pb.

SF3B1
JAK2
CRLF2
CALR
MPL
BRCA1
TP53
IKZF1
EZH2
MLL
KIT
FLT3
RB1
PDGFRB
JAK3
BRCA2
CBL
PDGFRA
WT1
PTEN
KRAS
BRAF
CEBPA
P2RY8
PAX5
IL7
ABL1

28 genes en total

 

### Tarea pregunta 3: Realice el filtrado de variantes con dos filtros, DP<10 y uno adicional que usted proponga.

```
java -jar /opt/GenomeAnalysisTK-3.7-0/GenomeAnalysisTK.jar \
-T VariantFiltration \
-R /datos/reference/genomes/hg19_reference/hg19.fasta \
-V S14_RAW_SNP.vcf \
--filterExpression "DP < 10" --filterName "LowDP" \
--filterExpression "MQ < 40.0" --filterName "LowMQ" \
-o S14_FILTERED_SNP2.vcf
```

Ejemplo extracto archivo S14 post filtro SNP
```
#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  sample
chr1    43804232        .       C       T       62.77   PASS    AC=1;AF=0.500;AN=2;BaseQRankSum=-0.566;ClippingRankSum=0.000;DP=19;ExcessHet=3.0103;FS=0.000;MLEAC=1;ML
chr1    43814864        rs839995        T       C       159.77  PASS    AC=1;AF=0.500;AN=2;BaseQRankSum=3.067;ClippingRankSum=0.000;DB;DP=11;ExcessHet=3.0103;FS=0.000;
chr2    198265350       rs12621129      T       C       653.77  PASS    AC=2;AF=1.00;AN=2;DB;DP=27;ExcessHet=3.0103;FS=0.000;MLEAC=2;MLEAF=1.00;MQ=60.00;QD=24.21;SOR=0
chr2    198266943       rs788019        C       T       1140.77 PASS    AC=2;AF=1.00;AN=2;DB;DP=42;ExcessHet=3.0103;FS=0.000;MLEAC=2;MLEAF=1.00;MQ=60.00;QD=27.16;SOR=1
chr3    48838364        rs7611628       T       C       71.03   FILTER  AC=2;AF=1.00;AN=2;DB;DP=4;ExcessHet=3.0103;FS=0.000;MLEAC=2;MLEAF=1.00;MQ=59.51;QD=17.76;SOR=0.
chr4    55129831        rs55947416      C       T       157.80  FILTER  AC=2;AF=1.00;AN=2;DB;DP=7;ExcessHet=3.0103;FS=0.000;MLEAC=2;MLEAF=1.00;MQ=60.00;QD=22.54;SOR=0.
chr4    55139978        rs1492765       T       C       317.77  PASS    AC=2;AF=1.00;AN=2;DB;DP=14;ExcessHet=3.0103;FS=0.000;MLEAC=2;MLEAF=1.00;MQ=60.00;QD=22.70;SOR=0

     15 FILTER
     48 PASS
```


Aplicacion 2 filtros
```
grep -v "^#" S14_FILTERED_SNP2.vcf | cut -f7 | sort | uniq -c
     15 LowDP
     48 PASS
```

Para indels 2 filtros
```
java -jar /opt/GenomeAnalysisTK-3.7-0/GenomeAnalysisTK.jar \
-T VariantFiltration \
-R /datos/reference/genomes/hg19_reference/hg19.fasta \
-V S14_RAW_INDEL.vcf \
--filterExpression "DP < 10" --filterName "LowDP" \
--filterExpression "MQ < 40.0" --filterName "LowMQ" \
-o S14_FILTERED_INDEL2.vcf
```

```
grep -v "^#" S14_FILTERED_INDEL2.vcf | cut -f7 | sort | uniq -c
      7 LowDP
     12 PASS
```

**Combinar ambos filtros con apliacion de 2 filtros, se crea archivo nuevo llamado S14_FILTER_VARIANTS2.vcf**
```
java -jar /opt/GenomeAnalysisTK-3.7-0/GenomeAnalysisTK.jar -T CombineVariants -R /datos/reference/genomes/hg19_reference/hg19.fasta --variant:foo S14_FILTERED_SNP2.vcf --variant:bar S14_FILTERED_INDEL2.vcf -o S14_FILTER_VARIANTS2.vcf -genotypeMergeOptions PRIORITIZE -priority foo,bar
```
```
grep -v "^#" S14_FILTERED_VARIANTS2.vcf | cut -f7 | sort | uniq -c

22 LowDP
60 PASS
```


| Tipo de variante | Total detectadas | PASS | Filtradas (solo 1 filtro) | Filtradas (ambos filtros) | Total filtradas |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **SNPs** | 63 | 48 | 15 | 0 | 15 |
| **INDELs** | 19 | 12 | 7 | 0 | 7 |
| **Totales** | 82 | 60 | 22 | 0 | 22 |

**Nota importante: Al incorporar filtro por CAlidad de mapeo (MQ<40) no se descartaron SNPS o INDELS. Posibles acciones probar con un filtro mas estricto**

### Tarea Pregunta 4: Visualice una variante en IGV, mostrando tracks tanto para el alineamiento (bam) como las variantes detectadas (VCF). Asegúrese de usar un tamaño de ventana que muestre suficiente detalle como para leer la secuencia de referencia, pero sin un zoom excesivo para que se logre ver algo de contexto de secuencia. Ojalá que se vean otras variantes al rededor de la central. Incluya un track con los genes. Si no se ve ningún gen cercano a la variante, elija otra variante.

**Se ejecutó desde el servidor** 
```
module load igv/2.6.3
igv.sh -g /datos/reference/genomes/hg19_reference/hg19.fasta S14_recall_reads.bam,S14_FILTER_VARIANTS2.vcf chr17:7579600-7579680
```

![Visualización de variantes en chr17:7579600-7579680 en IGV](IGVS14.png)


### Tarea 5: Realice una anotación de las variantes con la herramienta en línea VEP. Asegúrese de usar la versión del genoma que utilizó en el alineamiento. Incluya anotaciones de Significancia clínica y puntajes CADD. Baje la tabla de variantes anotadas en formato TXT y fíltrela (por ejemplo en R) para generar una tabla que solo contenga variantes con un valor distinto a "benign" en la columna "CLIN_SIG" o un valor de CAAD > 20. Incluya incluya la tabla filtrada en su informe (si hubo variantes que pasaron los filtros) e interprete sus resultados. En la sección conclusiones, asegúrese de concluir algo sobre la muestra (presencia o no de mutaciones con potencial patogénico).


Se ingresaron variantes presentes en archivo S14_PASS_VARIANTS.vcf a plataforma [Ensembl VEP (GRCh37)](https://www.ensembl.org/Tools/VEP)

Posteriormente se relaizó un filtrado por significancia clínica e indice CADD la cual es una herramienta para evaluar el posible impacto negativo de variantes, dejando solo aquellas que tengan un CADD>20

| Ubicación | Alelo referencia | Alelo alternativo | Gen | Tipo mutación | CADD_PHRED |
| :--- | :---: | :---: | :--- | :--- | ---: |
| 1:43804232 | C | T | MPL | missense_variant | 23.8 |
| 4:55156691 | A | C | PDGFRA | missense_variant | 22.7 |
| 4:55156691 | A | C | FIP1L1 | missense_variant | 22.7 |
| 13:28624294 | G | A | FLT3 | missense_variant | 21.0 |



De las variantes filtradas con un CADD>20, solo se encontraronm 4 que cumplian este criterio. La variante observada en el gen MPL corresponde a unavariante misssense, la cual cambia el aminoacido respectivo de Prolina a Serina, y se ha descrito una correlacion con distntinso tipos de patologicas neoplasicas como lo es Leucemia mieloide aguda y disitntos tipos de carcinoma. Para als variantes en los genes PDGFRA y PIP1L1 se observaron indices CADD identicos. Ambas se enceuntran relacionadas tambien en patologias neoplaticas, principlsmente leucemias mieloides y linfoides agudas, y disitntos tipos de carcinoma. Finalmente FLT3, con un indice CADD de 21, tmabien coresponde a una mutacion missense cambiando aminoacido T/M en la posicion 680, no obstante esta ultima clasificada como "Benigna" por ClinVar. 


## Conclusión llamado de variantes

En la muestra S14 se identificaron 60 variantes de alta confianza (PASS) tras el procesamiento con GATK, detectando mutaciones con un alto CADD score. En particular, las sustituciones missesense en MPL y PDGFRA superaron el umbral CADD_PHRED > 20, lo que supone un posible foco de estudio en esta muestra, evaluando justamente el impacto de estas mutaciones en el paciente. 
En este taller destaca el procesamiento de manera íntegra y reprpducible los datos de secuenciación dirigida desde el control de calidad del alineamiento hasta el llamado de variantes. Se evidencio una alta calidad en la secuenciacion y el mapeo utilizando como herrmaienta para el analisis Qualimap. Posteriormente se detectaron 82 variantes mediante GATK HaplotypeCaller las que fueron sometidas a filtro de cobertura y caldiad de mapeo, finalizando con un conjunto de 60 variantes de alta confianza (PASS: 48 SNPs y 12 Indels) que fueron inspeccionadas visualmente en IGV y anotadas funcionalmente mediante Ensembl VEP con el fin identificar las variantes de relevancia clinica en la muestra. Como principal complicación técnica surgió la imposibilidad inicial de ejecutar VEP , inconveniente que fue resuelto mediante el uso de la plataforma en línea de Ensembl VEP. Finalmente el uso de herramientas bioinformáticas estandarizadas de control de calidad, llamado, visualización y anotación demostró ser una estrategia robusta y confiable para discriminar variantes y discriminar aquellas que podrian tener un efecto nocivo en el paciente. 


