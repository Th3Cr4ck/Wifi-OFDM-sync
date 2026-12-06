---
title: "Efficient Inner Receiver Design for OFDM-Based WLAN Systems: Algorithm and Architecture"
autores: Troya, Maharatna, Krstić, Grass, Jagdhold, Kraemer
año: 2007
revista: IEEE Transactions on Wireless Communications, vol. 6, no. 4, pp. 1374-1385
tags: [paper, OFDM, sincronizacion, 802-11a, CFO, CORDIC]
---
# Idea general
Sincronizador diseñado para **IEEE 802.11a** con optimización conjunta de algoritmo y arquitectura VLSI (potencia, área y latencia). Debe terminar dentro del preámbulo (**16 µs**) y hace:

1. Detección de trama (FD)
2. Tiempo de símbolo (STO)
3. Estimación y corrección de CFO
4. Extracción de la estimación de canal de referencia

Orden de operaciones: **FD → CFO (estimar y corregir con NCO) → STO (correlación cruzada) → FFT para CTF de referencia**.

## 1. Autocorrelacionadores (símbolos cortos)
Cada uno: línea de retardo $N_d$ + conjugado + multiplicador complejo + media móvil de longitud $N_{avg}$ (coeficientes todos 1).

$$J_x(k)\approx e^{-j2\pi\epsilon\frac{\Delta f}{f_s}N_d}\sum_{l=0}^{N_{avg}-1}|s(l-k)|^2$$

La fase depende solo del CFO:

$$\hat\epsilon=\frac{f_s}{2\pi N_d\Delta f}\,\tan^{-1}\!\big(J_x^*(k)\big),\qquad |\hat\epsilon|<\frac{f_s}{2N_d\Delta f}$$

| Autocorrelador | $N_d = N_{avg}$ | Rango | Uso |
|---|---|---|---|
| Fino ($\alpha$) | 64 | $\lvert\alpha\rvert<0.5$ | Parte fraccionaria, poco ruido |
| Grueso ($\beta$) | 16 | $\lvert\beta\rvert<2.0$ | Parte entera, más ruidoso |

## 2. Detección de trama (plateau detector)
Se detecta la **meseta** de $|J_F(k)|^2$ (autocorrelador de 64).

- **Diferenciador:** $J_{diff}(k)=|J_F(k)|^2-|J_F(k-N_{diff})|^2$, con $N_{diff}=16$ (detecta la meseta en su punto medio).
- **Detector de picos** (distingue máximo absoluto de relativos, por ruido y AGC):
  - *Instantáneo:* comparador + contador. Si nadie supera el máximo durante cierto tiempo, hay pico relativo.
  - *De grupo:* acumula en grupos de 6 muestras y detecta el flanco de bajada.
  - Si ambos coinciden → pico absoluto → trama detectada.

## 3. CFO
- Estimación **en un solo disparo** al detectar la trama (ambos autocorrelacionadores están en meseta).
- $\beta$ actúa como **puntero de rango** (parte entera: −1, 0, +1) y $\alpha$ da la parte fraccionaria. Se combinan con una regla por tramos (no es combinación lineal, porque $\alpha$ no es lineal en todo el rango).
- Rango cubierto: **±1.5** subportadoras (el estándar exige ±0.75 con ±20 ppm a 5.8 GHz).
- Corrección con **NCO**. Un **CORDIC** hace ambas tareas: modo acumulación → arcotangente, modo rotación → NCO.

## 4. Tiempo de símbolo
Usa la **secuencia larga conocida**, con el CFO ya corregido.

- **Correlación cruzada** con referencia de **32 muestras** (T1 del símbolo largo).
- Multiplicadores complejos sustituidos por **XNOR de 1 bit** (solo el bit de signo) para ahorrar área.
- Umbral sobre el **primer pico**. Las 64 muestras siguientes ({T2, T1}) entran a la FFT para la CTF de referencia, multiplicando por $(-1)^k$ para quitar la fase lineal.
- Se usa un solo símbolo largo (menos latencia) → penalización de **3 dB** de SNR en la referencia.

## 5. Seguimiento: Digital Timing Loop (SCFO)
- Usa los **4 pilotos**: compara la fase residual con referencias *early* y *late*; la diferencia de potencias es el discriminador de timing.
- Filtro pasabajos ($K_e=0.01$) + palabra de control $w(l)$ actualizada cada símbolo (4 µs).
- Corrección **antes de la FFT** con interpolador **Lagrange de 1.er orden (Farrow)**. Órdenes mayores hacen inestable el lazo.
- Diseñado para hasta **80 ppm** de error de reloj combinado (≈ 8.8 muestras acumuladas en la trama más larga).

## Resultados y limitaciones
- El **AGC** es el factor más crítico para la detección (ruido amplificado y saturación al inicio). Mitigación: poner en cero las muestras saturadas antes del detector de trama.
- Desviación estándar del estimador de CFO con cota mínima ≈ **0.01** subportadoras.
- Con 1 bit y 32 muestras la correlación cruzada es débil; las simulaciones sugieren **64 muestras**, pero mantienen 32 por latencia.
- Detección de pico por umbral simple; una búsqueda activa sería más robusta a costa de latencia.

## Conceptos clave
Autocorrelación con retardo · plateau · puntero de rango (entero/fraccionario) · CORDIC (atan + NCO) · correlación cruzada de 1 bit · timing loop con pilotos y Farrow