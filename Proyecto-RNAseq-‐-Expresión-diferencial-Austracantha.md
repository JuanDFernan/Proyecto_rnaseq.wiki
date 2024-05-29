# Introducción 

Para este proyecto se realizó un análisis de expresión diferencial en arañas navideña australiana (_Austracantha minax_), comparando la transcripción entre los diferentes ecomorfos: Black (B) y White (W). En este git describimos la metodología post-secuenciación utilizada para el análisis de estas lecturas, abarcando desde filtraje de calidad hasta la comparación de los perfiles de transcripción. 

Por Juan Diego Fernández, Edgar Pardo y Juan Pablo Madrid.

# 1. Análisis de Calidad. 

Inicialmente se realizó el análisis de calidad utilizando [FastQC](https://github.com/s-andrews/FastQC), el script utilizado puede ser encontrado en los archivos de este repositorio.

```
module load fastqc/0.11.7    

fastqc  unfixrm*
```
El código presentado para el  [FastQC](https://github.com/JuanDFernan/Proyecto_rnaseq/blob/main/sc_fastqc.sh) corresponde al utilizado finalmente, FastQC fue realizado en dos momentos del análisis, antes y después de hacer el filtrado de lecturas contaminantes y la remoción de adaptadores, procedimientos explicados más adelante. 




 