# Introducción 

Para este proyecto se realizó un análisis de expresión diferencial en arañas navideña australiana (_Austracantha minax_), comparando la transcripción entre los diferentes ecomorfos: Black (B) y White (W). En este git describimos la metodología post-secuenciación utilizada para el análisis de estas lecturas, abarcando desde filtraje de calidad hasta la comparación de los perfiles de transcripción. 

Por Juan Diego Fernández, Edgar Pardo y Juan Pablo Madrid.

# 1. Análisis de Calidad. 

Inicialmente se realizó el análisis de calidad utilizando [FastQC](https://github.com/s-andrews/FastQC), el script utilizado puede ser encontrado en los archivos de este repositorio.

```
module load fastqc/0.11.7    

fastqc  unfixrm*
```
El código presentado para el [FastQC](https://github.com/JuanDFernan/Proyecto_rnaseq/blob/main/sc_fastqc.sh) corresponde al utilizado finalmente, FastQC fue realizado en dos momentos del análisis, antes y después de hacer el filtrado de lecturas contaminantes y la remoción de adaptadores, procedimientos explicados más adelante. 

# 2. Limpieza de las muestras 
## 2.1 Remoción k-mers 
Se realizó una remoción de k-mers con rcorrector, se realizó un loop para esto:
```
folder="/home/class.fs/data/juan_fernandez/proyecto_RNA"
for file_R1 in "$folder"/G1_A_B1_22HWF7LT3_ACTTCAAGCG-GAACCATGAA_L006_R1.fastq.gz \
                "$folder"/G1_A_B2_22HWF7LT3_TCAGAAGGCG-GGCCATCATA_L006_R1.fastq.gz \
                "$folder"/G1_A_W2_22HWF7LT3_TTGGAATTCC-ACGTCAATAC_L006_R1.fastq.gz \
                "$folder"/G1_A_W3_22HWF7LT3_CCTCTACATG-GATACCTCCT_L006_R1.fastq.gz
do
    file_R2="${file_R1/_R1/_R2}"
    run_rcorrector.pl -t 10 -1 "$file_R1" -2 "$file_R2" -od filtered_reads
done

```
Posteriormente al rcorrector se removieron los kmers con el siguiente script de [python](https://github.com/JuanDFernan/Proyecto_rnaseq/blob/main/python.sh): 

```
module load python/2.7.10
python2 /opt/ohpc/pub/apps/TranscriptomeAssemblyTools/FilterUncorrectabledPEfastq.py \
-1 G1_A_W3_22HWF7LT3_CCTCTACATG-GATACCTCCT_L006_R1.cor_trimmed.fq.gz -2 G1_A_W3_22HWF7LT3_CCTCTACATG-GATACCTCCT_L006_R2.cor_trimmed.fq.gz
```
## 2.2 Remoción Adaptadores

Luego de la remoción de Kmers, se eliminaron los adaptadores con [TrimGalore](https://github.com/JuanDFernan/Proyecto_rnaseq/blob/main/corrido_trim.sh)
```
module load conda/4.9.2

source activate /datacnmat01/biologia/biologia.evolutiva/usuarios/class.fs/.conda/envs/ipyrad

trim_galore --cores 12 --phred33 --output_dir /datacnmat01/biologia/biologia.evolutiva/usuarios/class.fs/juan_fernandez/proyecto_RNA/filtered_reads --length 36 -q 5 --stringency 1 -e 0.1 *.cor.fq.gz

```
 
## 2.3 Filtrado lecturas contaminantes 

Para la eliminación de lecturas contaminantes se descargó la base de datos de silva: 
```
wget https://www.arb-silva.de/fileadmin/silva_databases/release_138_1/Exports/SILVA_138.1_LSUParc_tax_silva.fasta.gz
wget https://www.arb-silva.de/fileadmin/silva_databases/release_138_1/Exports/SILVA_138.1_SSUParc_tax_silva.fasta.gz
```

Posteriormente se concatenaron las secuencicias y se creó una base de datos con las lecturas contaminantes utilizando bowtie: 
```
bowtie2-build contaminantes.fasta transcriptoma_index
```
Y se alinearon los transcritos con esta base de datos: 

```
module load  bowtie2/2.4.4
bowtie2 --quiet --very-sensitive-local --phred33  -x transcriptoma_index -1 G1_A_B1_22HWF7LT3_L006_R1.cor_trimmed.fq.gz -2 G1_A_B1_22HWF7LT3_L006_R2.cor_trimmed.fq.gz --threads 6 --met-file bowtie2_metrics.txt --al-conc-gz blacklist_paired_aligned.fq.gz --un-conc-gz blacklist_paired_unaligned.fq.gz --al-gz blacklist_unpaired_aligned.fq.gz \
--un-gz blacklist_unpaired_unaligned.fq.gz

```

# 3. Ensamblaje 

Se realizó un ensamblaje de novo con Trinity con el siguiente script

```
module load conda
source activate /datacnmat01/biologia/biologia.evolutiva/fabianc.salgado/POCtrinity/
module load perl/5.32.0

Trinity --seqType fq --SS_lib_type RF --max_memory 10G --CPU 8 \
--min_contig_length 2000 --left ./*R1.cor_trimmed.fq --right ./*R2.cor_trimmed.fq \
--output ./trinity_out
```

# 4. Expresión diferencial

Para la visualización de los datos se utilizó el software R ya que este contiene los paquetes necesarios para la realización de los gráficos que permiten hacer las comparaciones de la matriz de datos.

Primeramente cargamos los paquetes necesarios para crear los gráficos:

```
library("ggplot2")
library(gridExtra)

```

## Volcanoplots
Para los volcanoplots se utilizó el siguiente script:

```


```
## Análisis escalamiento multidimensional (NMDS)
El PCA o NMDS se obtuvo a partir de este script:

```
Se le asignan colores a cada ecotipo:
colores <- c("black","grey","darkblue", "brown")

Gráfico:

pdf("plotMDS_2.pdf")
plotMDS(y, col = colores[group], pch = 8, 
        main = "Gráfico de Análisis MDS",
        xlab = "Eje X",
        ylab = "Eje Y")
legend("bottomleft", legend = levels(group), pch = 8, col = colores, title = "Grupos") # Leyenda en la esquina inferior izquierda
dev.off()



```
## Heatmap
Para el heatmap corrimos el siguiente código:

```


```






