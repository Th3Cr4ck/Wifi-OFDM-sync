Al implementar un modelo de canal, este puede tener varios caminos de propagación. Los retardos de camino no siempre son múltiplos exactos del periodo de muestreo (a 10 MHz, 100 ns), por eso se implementa un **filtro interpolador** FIR. Un FIR causal no puede tener su pico más alto en el tap 0 sin recortar la sinc, por eso el pico se centra unos taps más adelante. Este desplazamiento centrado es **ChannelFilterDelay**. 

Todos los caminos llegan retrasados *ChannelFilterDelay* muestras respecto a su retardo "verdadero".

Este retraso no es relacionable con efectos físicos, sino puramente de simulación del canal. 

# Efectos sobre la simulación

Dado que el modelo del canal es a partir del FIR, y que no tenemos el pico maximo en la muestra 0, las muestras precedidas al pico contienen energía del lóbulo anterior de la sinc, y no es simple y solamente un pico maximo.

En la etapa de sincronización se estima el índice de mayor energía, por lo que al estimar y reconstruir el canal en la etapa de ecualización, la respuesta al impulso será la de esta fir con la sinc recortada, pero desplazada circularmente a la izquierda, con el pico en la muestra 0. De esta manera el lóbulo anterior de energía al pico ahora estará en las última muestras, y causará errores de ecualización.
![[ChannelFilterDelayPlot.png]]


Es por eso que, en simulación, es necesario agregar, además,  un retardo en el índice de sincronización estimado, con el fin de mantener la respuesta al impulso lo más parecido al modelo del canal aplicado a la señal.
