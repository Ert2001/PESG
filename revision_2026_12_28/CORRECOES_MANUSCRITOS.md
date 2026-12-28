# Corrigenda técnica dos manuscritos / Technical manuscript corrigendum

**28/12/2026 — revisão computacional complementar, não revisada por pares.**
Aplica-se aos preprints originais em português e inglês. Os PDFs originais permanecem inalterados; este documento fornece substituições explícitas de metodologia, resultados e conclusão, para incorporação após revisão do autor.

## 1. Tabela substitutiva — esfera / Replacement table — sphere

1.048.576 pontos gerados; 1.047.128 válidos na interseção das máscaras. RMS de forma = RMS de log(a/b); RMS de área normalizado = RMS de log(|J|/mean(|J|)). Menor é melhor. J mínimo e máximo referem-se à escala nativa descrita no protocolo.

| Projeção / Projection | Shape RMS | Normalized area RMS | J min | J max | Angular P95 (deg) |
|---|---:|---:|---:|---:|---:|
| PESG V3-12 | 0.450848 | 2.813e-08 | 0.999979918 | 1.00000646 | 38.3075 |
| Berghaus star 5 lobes (D3, south-centred) | 0.466952 | 2.201e-01 | 0.439145861 | 1.57079187 | 53.6633 |
| PESG V4-12 | 0.480420 | 5.747e-08 | 0.999943589 | 1.00000434 | 41.7578 |
| Goode Homolosine (PROJ IGH) | 0.493436 | 1.057e-09 | 0.999999855 | 1.00000023 | 59.1064 |
| Winkel Tripel (PROJ) | 0.494623 | 2.334e-01 | 0.818309986 | 213.230884 | 51.3280 |
| PESG V3-6 | 0.526942 | 7.135e-08 | 0.999933002 | 1.00000901 | 50.9769 |
| PESG V4-6 | 0.539421 | 5.657e-08 | 0.999973584 | 1.00004061 | 52.5950 |
| Robinson (PROJ) | 0.551512 | 2.185e-01 | 0.815401639 | 89.1141768 | 60.6570 |
| PESG V4-4 | 0.596972 | 4.005e-08 | 0.999995056 | 1.00003706 | 59.9082 |
| Gringorten square (D3 double-square) | 0.618918 | 8.576e-09 | 0.999996973 | 1.00000097 | 54.4734 |
| PESG V4-4 continuity-max | 0.652956 | 4.415e-08 | 0.99999127 | 1.00002807 | 67.1849 |
| Collignon octahedral (PESG reference) | 0.722493 | 1.295e-09 | 0.99999976 | 1.00000008 | 53.4544 |
| Equal Earth (PROJ) | 0.728235 | 1.110e-09 | 0.999999857 | 1.0000003 | 72.5376 |
| Mollweide (PROJ) | 0.771474 | 1.003e-09 | 0.999999843 | 1.00000024 | 84.1867 |
| Lambert azimuthal South (PROJ) | 1.414433 | 1.477e-09 | 0.999999696 | 1.00000029 | 129.6156 |
| Collignon pseudocylindrical (PROJ) | 1.470305 | 1.634e-09 | 0.99999981 | 1.00000044 | 117.6665 |

## 2. WGS84 — tabela substitutiva / Replacement table

1.048.576 pontos gerados uniformemente em área elipsoidal; 1.048.519 válidos comuns. O resultado anterior de 131.072 pontos não deve ser descrito como a validação de um milhão.

| Modelo | Shape RMS | Raw area RMS | J min | J max | Angular P95 (deg) |
|---|---:|---:|---:|---:|---:|
| PESG V3-6 | 0.525758 | 8.012e-08 | 0.999934134 | 1.00000811 | 50.9500 |
| PESG V3-12 | 0.449287 | 2.625e-08 | 0.999984703 | 1.00000839 | 38.1918 |
| PESG V4-6 | 0.538263 | 5.122e-08 | 0.999989774 | 1.00004165 | 52.5697 |
| PESG V4-12 | 0.478977 | 5.901e-08 | 0.999943612 | 1.00000417 | 41.6811 |
| PESG V4-4 | 0.596042 | 4.121e-08 | 0.999991852 | 1.0000365 | 59.8911 |
| PESG V4-4 continuity-max | 0.652181 | 4.160e-08 | 0.999980476 | 1.00002937 | 67.1847 |

## 3. Transformação inversa / Round-trip validation

Substituir os números anteriormente não reproduzidos pelo teste efetivamente executado. Cada linha contém 100.000 pontos aleatórios; os erros são em graus. A latitude e a longitude ponderada são máximos absolutos observados, não limites teóricos.

| Modelo | Datum | Válidos | Max latitude | Max longitude*cos(lat) | Max local angular error |
|---|---|---:|---:|---:|---:|
| PESG V3-6 | sphere | 100000 | 6.939e-14 | 1.694e-12 | 1.694e-12 |
| PESG V3-6 | WGS84 | 100000 | 9.862e-12 | 7.696e-13 | 9.862e-12 |
| PESG V3-12 | sphere | 100000 | 5.684e-14 | 1.179e-12 | 1.179e-12 |
| PESG V3-12 | WGS84 | 100000 | 9.862e-12 | 1.207e-12 | 9.862e-12 |
| PESG V4-6 | sphere | 100000 | 7.105e-14 | 6.986e-13 | 6.986e-13 |
| PESG V4-6 | WGS84 | 100000 | 9.862e-12 | 6.955e-13 | 9.862e-12 |
| PESG V4-12 | sphere | 100000 | 5.862e-14 | 1.368e-12 | 1.368e-12 |
| PESG V4-12 | WGS84 | 100000 | 9.862e-12 | 2.081e-12 | 9.862e-12 |
| PESG V4-4 | sphere | 100000 | 5.951e-14 | 8.022e-13 | 8.022e-13 |
| PESG V4-4 | WGS84 | 100000 | 9.862e-12 | 6.576e-13 | 9.862e-12 |
| PESG V4-4 continuity-max | sphere | 100000 | 6.217e-14 | 7.954e-13 | 7.956e-13 |
| PESG V4-4 continuity-max | WGS84 | 100000 | 9.862e-12 | 7.919e-13 | 9.862e-12 |

## 4. Faixa polar sul / Southern polar band

Faixa lat <= -60° na esfera, 70.239 pontos comuns. Não é uma máscara de terra da Antártida; manter os resultados antigos de terra claramente identificados.

| Projeção | Shape RMS |
|---|---:|
| Berghaus star 5 lobes (D3, south-centred) | 0.026410 |
| PESG V3-6 | 0.039683 |
| PESG V4-6 | 0.039683 |
| PESG V4-4 continuity-max | 0.039683 |
| PESG V4-4 | 0.039683 |
| PESG V4-12 | 0.039683 |
| PESG V3-12 | 0.039683 |
| Lambert azimuthal South (PROJ) | 0.039683 |
| Collignon octahedral (PESG reference) | 0.563565 |
| Goode Homolosine (PROJ IGH) | 0.838465 |
| Winkel Tripel (PROJ) | 0.876353 |
| Gringorten square (D3 double-square) | 0.911077 |
| Robinson (PROJ) | 1.229098 |
| Mollweide (PROJ) | 1.507823 |
| Equal Earth (PROJ) | 1.637267 |
| Collignon pseudocylindrical (PROJ) | 3.405666 |

## 5. Texto substitutivo — método e conclusão (PT)

Foram avaliadas 1.048.576 amostras Sobol de área uniforme na esfera e, separadamente, no elipsoide WGS84 por latitude autálica. Para garantir comparabilidade, as estatísticas principais foram recalculadas na mesma interseção de máscaras, com as mesmas diferenças centrais e controle de estabilidade. A amostra efetiva na esfera foi 1.047.128 pontos; no WGS84, 1.048.519. O determinante jacobiano foi estimado numericamente em coordenadas locais ortonormais. O erro RMS de área normalizado remove diferenças de escala global, enquanto o RMS bruto permanece disponível para verificar a normalização equivalente. A transformação inversa foi implementada e testada em 100.000 pontos por configuração e datum, sem falha acima da tolerância local de 10^-7 graus; os máximos observados substituem os valores anteriores sem código executável.

A PESG V3-6 e a PESG V4-6 obtiveram RMS global de forma 0.526942 e 0.539421, respectivamente, com aumento de 2.37% da V3 para V4 nesta máscara comum. O comprimento de cortes sobre terra congelado anteriormente reduziu-se de 10.013,103 km para 7.734,579 km (22,76%); essa é uma medição do experimento anterior, não recalculada nesta validação diferencial. Ambas têm J próximo de 1 e menor RMS de forma que Gringorten, Robinson, Collignon octaédrica, Equal Earth, Mollweide, Lambert sul e Collignon pseudocilíndrica nas variantes testadas; porém Berghaus, Goode e Winkel Tripel têm RMS de forma menor. Berghaus e Winkel Tripel não são equivalentes. Goode é equivalente e tem menor RMS global, mas mais distorção na faixa polar sul. Berghaus tem RMS de forma menor na faixa polar sul que PESG, à custa de distorção de área. As variantes PESG de 12 pontas reduzem RMS de forma global, com trade-offs de interrupção. Não se afirma superioridade universal, novidade prioritária comprovada ou equivalência global demonstrada somente por diferenças finitas.

## 6. Replacement methods and conclusion (EN)

We evaluated 1,048,576 uniformly area-sampled Sobol points on the sphere and separately on the WGS84 ellipsoid using authalic latitude. For comparability, the principal statistics were recomputed on the same intersection of valid masks, using the same central finite-difference and stability protocol. Effective samples were 1,047,128 and 1,048,519, respectively. The Jacobian was estimated numerically in an orthonormal tangent basis. Normalized area RMS removes global scale differences; raw area RMS is retained to check the equal-area normalization. An inverse mapping was implemented and tested on 100,000 points for each configuration and datum, without any error exceeding the 10^-7-degree local tolerance; the observed maxima replace the previously unreproduced inverse values.

PESG V3-6 and V4-6 achieved global shape RMS values of 0.526942 and 0.539421, respectively (2.37% increase on the common mask). The earlier frozen land-cut length decreased from 10,013.103 km to 7,734.579 km (22.76%); these cut lengths were not recalculated by this differential validation. Both six-lobed models have J close to unity and lower shape RMS than the tested Gringorten, Robinson, octahedral Collignon, Equal Earth, Mollweide, south-polar Lambert, and pseudocylindrical Collignon implementations. Berghaus, Goode and Winkel Tripel have lower shape RMS. Berghaus and Winkel Tripel are not equal-area; equal-area Goode performs better globally on shape RMS but worse in the southern polar band. Berghaus has lower shape RMS than PESG in that band at the cost of area distortion. The twelve-lobed PESG variants have lower global shape RMS with interruption trade-offs. This is not a claim of universal superiority, proven priority, or a proof of exact area preservation solely from numerical differentials.

## 7. Revisão editorial / Editorial action

- Reconcile all tables against the machine-readable new CSV; label previous experiments as historical data.
- Clarify that the Airy-Kavraisky column in the original validation was defined as half the log-axis-ratio RMS.
- State that the equality of Jacobian is mathematical only on differentiable interiors under the stated parameter constraints; poles/cuts require domain qualifications.
- Retain original data and manuscript PDFs. The current corrigendum should be read with them; incorporate these replacements into the next manuscript revision after author review.
- Cite exact software versions, upstream projection choices and AI assistance per README. No DOI, peer review or priority claim is inferred from this supplement.

