> **Pregunta 0.1.** ¿Por qué la pureza (fracción de células tumorales) de las muestras **M** es tan baja, y en algunos casos 0? ¿Qué esperas encontrar en el VCF de una muestra M con 0 % de tumor?

Tras recibir tratamiento, si el paciente responde, el tratamiento debería reducir el tumor drasticamente, quedando pocas celulas residulaes tumorales. En algunos pacientes es 0 dado que el tratamiento eliminó por completo las células tumorales detectables al momento de la toma de muestra.
En el VCF de una muestra con 0% de tumor no se deberánencontrar mutaciones sompaticas tumorales. EN caso de encontrar podrían significar erorres en la secuenciación. Se podrían encontrar variantes germinales (SNPs o Indels).

#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	NORMAL	TUMOR
chr1	1399006	.	G	A	.	PASS	GENE=CCNL2;CONSEQUENCE=intron_variant;IMPACT=MODIFIER;HGVSc=c.288+13C>T;HGVSp=.;TRINUC=GGC;CALLERS=M2,ST	GT:AD:DP:AF	0/0:39,1:40:0.025	0/1:34,5:39:0.128

> **Pregunta 1.1.** En la primera variante, ¿cuántas lecturas apoyan el alelo alternativo en el **tumor** y cuántas en el **normal**? ¿Por qué es importante que el normal tenga casi 0 lecturas alternativas?

0/1:34,5:39:0.128. AD: 5 lecturas apoyan al alelo alternativo en el tumor

GT:AD:DP:AF	0/0:39,1:40:0.025.  AD: 1 lectura apoya el alelo altetnativo en el normal.

ES importante que el normal tnwga casi 0 lecturas alternativas para confirmar el origen somatico de la variante. Si fuera una varable somatica no deberia ser encintrada en tejido normal, sirviendo de "baseline" para diferenciar los tipps de mutaciones.





> **Pregunta 1.2.** Si una mutación clonal y heterocigota está en un tumor diploide con pureza $p$, su VAF esperada es $p/2$. Con la pureza patológica de D (`r round(clin$pureza_patologia[clin$paciente=="PAC01" & clin$momento=="D"], 2)`), ¿qué VAF esperarías? ¿Coincide con el histograma?

imagen 1

La pureaza del pacientes PAC01-D es de 0.339629. Al aplicar la formula queda un valor de 0.1698145.  Esto implica que la VAF esperada deberoa ser cercana a 16-17%. En el histograma observado gran parte de los datos se agrupan entre 0.0 y 0.2, indicando que dicha VAF se cumple en el histograma. Un numero de variantes tiene una VAF cercana a 0.0-0.1 lo que podria indicar una menor frecuencia de dichas variantes, indicando que no estan presentes en todas las celulas tumorales (subclonales).

> **Pregunta 1.3.** 
¿Por qué la muestra M tiene casi todas sus variantes con VAF < 0,1? Plantea al menos dos explicaciones: una biológica y una técnica.

Esto se puede deber en primera instancia al correcto funcionamiento de la terapia qe recibio el paciente, disminuyendo de forma significativa el tejido tumoral, y con ellos las celulas que poseian las mutaciones somaticas. (explciación biológica)

Un segundo motivo que explique esto a la limitcion de la profunidad requerida. Para variantes de menor VAF se requiere una mayor profundidad para poder cuantificarlas y observarlas en el histograma, por lo que si existen variantes en este paciente, faltaría mayor proofundidad para poder identificarlas. 



 solo_D compartidas      solo_M 
        257           2         140 

Según el llamador, casi nada se comparte. ¿Significa que el tumor residual es otro tumor? **No necesariamente:** que una mutación no se *llame* no significa que esté *ausente*. Para comprobarlo usamos los **recuentos forzados**: el número de lecturas REF y ALT en **ambas** muestras en cada posición mutada del paciente.



Si M tiene una pureza de ~5 %, una mutación clonal y heterocigota tendrá una VAF esperada de ~2,5 %. Con una profundidad de 80×, ¿qué probabilidad hay de ver al menos 3 lecturas alternativas?


[1] 0.3332003

Tres pacientes tienen **0 % de tumor** en M según patología: `PAC02` y `PAC07` (con pCR) y `PAC06` (sin pCR, clasificado como no respondedor; ¿cómo puede ser? piensa en el muestreo del bloque de patología frente al lecho tumoral). En ellas, las lecturas alternativas en posiciones de D reflejan **ruido técnico** (o células tumorales aisladas que la patología no vio).

imagen 2

La aparente contradicción en PAC06 (pureza_patologia = 0 en M, pero pCR = No / Non-responder) se explica por la diferencia espacial entre el corte histológico que se secuencia y la evaluación patológica completa de toda la pieza quirúrgica (lecho tumoral y ganglios)

Imagen 3

> **Pregunta 2.1.** ¿TP53 persiste en la muestra residual de PAC01? ¿Cuántas lecturas la apoyan y qué tan convincente es esa evidencia?
3/104 lecturas apoyan la presencia de TP53 en la muestra residual de PAC01. Es convincente dado que la pureza de PAC01-M es del 5.09 %. La VAF esperada sería aporx 2.5% (2.69% observado para TP53).

> **Pregunta 2.2.** En la Fig. 2B, ¿qué pacientes muestran una persistencia por encima del ruido de fondo que definen las muestras con 0 % de tumor? ¿Por qué PAC05 es tan distinto?
Los pacietes que muestran una persistencia por encima del ruido de fondo corresponden a PAC01, PAC04, PAC05. Si bien PAC05 tiene una pureza cercana al 3.9% este pacietne presenta una frac_alt3_en_M cerana a 0.5, lo cual hace referencia a que mas de la mitad de las variantes encontradas siguen presente al momento de la cirugia, elemento que lo diferencia de PAC01 y PAC04.

> **Pregunta 2.3.** Las muestras M con 0 % de tumor tienen igualmente entre `r min(cohorte$llamados_en_M[cohorte$pureza_M == 0])` y `r max(cohorte$llamados_en_M[cohorte$pureza_M == 0])` variantes "somáticas" llamadas. ¿Qué son? ¿Qué consecuencia tiene esto al interpretar mutaciones "privadas de M" como evolución clonal?

Las variantes somáticas encotnradas en una muestra 0% de tumor puede corresponder a errores de secuenciación. Las muestras "privadsas de m", que hacen refercnai a aquellas mutaciones encontradas post intervención terapeutica pueden ser inerpretadas como mutaciones subclonales de celulas que ressitieron la terapia.


    missense_variant                     intron_variant                 synonymous_variant              splice_region_variant 
                               107                                 63                                 43                                 10 
                       stop_gained                5_prime_UTR_variant non_coding_transcript_exon_variant                3_prime_UTR_variant 
                                 8                                  7                                  6                                  4 


paciente
<chr>
subtipo
<chr>
mutaciones
<int>
Mb
<dbl>
TMB
<dbl>
PAC01	TNBC	115	49.5	2.32
PAC02	HER2+	85	49.8	1.71
PAC03	HR+	129	50.2	2.57
PAC04	HR+	67	49.9	1.34
PAC05	HR+	193	50.9	3.79
PAC06	HR+	69	50.0	1.38
PAC07	HER2+	34	42.8	0.79
PAC08	HER2+	87	50.8	1.71


> **Pregunta 3.1.** El umbral de TMB alto aprobado por la FDA para pembrolizumab, de forma agnóstica al tumor, es **≥ 10 mut/Mb** (medido con el panel FoundationOne CDx). ¿Alguno de estos tumores lo alcanza? ¿Por qué no es trivial comparar una TMB de WES con una de panel?

Ninguna, la muestra con mayor mut/Mb corresponde a PAC05 (193/50.9=3.79)

No es trivial debido a que la metodología y selección de genes es diferente entre los paneles y WES. WES al secuenciar todo el exoma puede enconrrar mutaciones que el panel ignora, lo que puede provocar, por ejemplo, que difiera el TMB de una tecnica versus la otra. 


## Espectro mutacional (SBS96) y atribución a firmas

El **espectro** es una *observación*: cuántas mutaciones hay de cada tipo en su contexto trinucleotídico. La **atribución a firmas** es una *estimación*: un modelo (aquí NNLS) que explica el espectro como mezcla de firmas COSMIC. Con pocas mutaciones, la estimación es muy incierta.

            C>A  C>G  C>T  T>A  T>C  T>G
  <0,05    0.02 0.12 0.82 0.00 0.03 0.01
  0,05–0,1 0.04 0.12 0.80 0.01 0.02 0.00
  0,1–0,2  0.09 0.22 0.59 0.03 0.05 0.02
  >0,2     0.11 0.20 0.50 0.05 0.09 0.05

> **Pregunta 3.2.** ¿Qué tipo de sustitución domina entre las variantes de VAF baja? Las muestras son tejido fijado en formalina e incluido en parafina (**FFPE**), y la formalina desamina citosinas. ¿Qué sugiere esto?
La sustitucipn que domina en las variantes de VAF bajas (<0.05) corresponden a C>T, C>G. La dormalina al desaminar citosinas las convierte en uracilo, lo que al momento de amplificarse durante la secuenciación se genera "sustituciones" causadas in vitro. ESto sugiere que las sustituciones en VAF bajos debens er interpretadas con la aplicación de filtros para evlauar si son ruido del proceso de secuenciación  o variabtes reales. 

## Figura 3 — TMB, espectro y firmas

Imagen 4

> **Pregunta 3.3.** Al filtrar por VAF ≥ 0,1, ¿qué firmas ganan peso? (SBS2/SBS13 = APOBEC; SBS1/SBS5 = "reloj"; SBS3 = déficit de recombinación homóloga; SBS30 se parece al daño por desaminación.) ¿Qué cambia en la interpretación?

SBS2 y SBS13 (mutagénesis mediada por APOBEC): Ambas aumentan de forma marcada (pasando juntas de ~0,28 a más de ~0,42 del total de mutaciones atribuidas), convirtiéndose en el proceso mutacional dominante de la cohorte (reflejado en los picos altos de T[C>T]A, T[C>T]T, T[C>G]A y T[C>G]T en el Panel A).

SBS3 (déficit de recombinación homóloga / BRCAness): Duplica aproximadamente su aporte relativo (subiendo de ~0,05 a ~0,12).


> **Pregunta 3.4.** Compara los intervalos de PAC01 (~250 SNV) con los de la cohorte. ¿Podrías afirmar que PAC01 tiene un déficit de recombinación homóloga (SBS3) con estos datos? ¿Qué dato adicional (por ejemplo, WGS, firmas de indels o de reordenamientos, o mutaciones en *BRCA1/2*) lo permitiría?

No es posibe atribuit que PAC01 tenga un deficit de recombinación homóloga (SBS3) con estos datos. Atribución prácticamente nula y estadísticamente indistinguible de cero: En el Panel C, el aporte estimado de SBS3 en PAC01 es mínimo (~2 %) y su intervalo de confianza del 95 % incluye el 0,00, por lo que no hay evidencia estadística de actividad de esta firma.


## Número de copias, pureza y CCF


imagen 6

imagen 6


## Figura 4 — Perfil de número de copias y CCF

imagen 7


> **Pregunta 3.6.** ¿Por qué el perfil de M es casi plano (diploide)? ¿Significa que el tumor residual perdió las alteraciones de número de copias?> **Pregunta 3.6.** ¿Por qué el perfil de M es casi plano (diploide)? ¿Significa que el tumor residual perdió las alteraciones de número de copias?





