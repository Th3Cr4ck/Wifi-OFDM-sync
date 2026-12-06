
| Model | RMS Delay <br>Spread (ns) | Clusters | K-Factor (LOS, <br>First Tap) | Typical<br>Environment |
| ----- | ------------------------- | -------- | ----------------------------- | ---------------------- |
| A     | 0                         | 1        | 0 dB                          | Flat Fading            |
| B     | 15                        | 2        | 0 dB                          | Residential            |
| C     | 30                        | 2        | 0 dB                          | Small Office           |
| D     | 50                        | 3        | 3 dB                          | Typical Office         |
| E     | 100                       | 4        | 6 dB                          | Large Office           |
| F     | 150                       | 6        | 6 dB                          | Large Space / Outdoor  |


| Property              | Model-A     | Model-B            | Model-C                            | Model-D | Model-E                 | Model-F                             |
| --------------------- | :---------- | :----------------- | :--------------------------------- | :------ | :---------------------- | :---------------------------------- |
| RMS delay spread (ns) | 0           | 15                 | 30                                 | 50      | 100                     | 150                                 |
| Maximum delay (ns)    | 0           | 80                 | 200                                | 390     | 730                     | 1050                                |
| Rician K-factor (dB)  | 0           | 0                  | 0                                  | 3       | 6                       | 6                                   |
| Number of taps        | 1           | 9                  | 14                                 | 18      | 18                      | 18                                  |
| Number of clusters    | 1           | 2                  | 2                                  | 3       | 4                       | 6                                   |
| Propagation scenario  | Flat fading | Indoor residential | Indoor residential or small office | Office  | Large office /warehouse | Large space indoor (pseudo-outdoor) |
