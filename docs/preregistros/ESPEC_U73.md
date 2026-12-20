# ESPEC U73 · Núcleos resueltos de las cuerdas de Q: longitud, ξ y emisión desde los contornos de U72

Escrito el 2026-12-08 18:16:58 +01:00 (Madrid) como borrador y congelado el 2026-12-08 20:33:14 +01:00 (Madrid), antes de ejecutar ninguna fila. Antecedentes conocidos: U67 (acción de Q), U67c (estimación lineal ξ ≈ 0,05 en ℓ ≈ 3,4 y veredicto OLVIDA), U72 (434 contornos persistentes, `results/u72/`) y U19b. Antes de este borrador solo se ha ejecutado: un cronometraje del paso de `TensorQ.fuerza` de U72 sobre un campo aleatorio (0,26 µs por nodo y paso, 4 hilos, float32), y la prueba de la tubería de `u73.py` con campos sintéticos (el par de cuerdas de `contornos.sintetico` como caja gruesa, refinamientos 8 y 4). Ningún campo cosmológico de U73 se ha evolucionado ni medido.

## Pregunta

U72 certificó contornos $\mathbb Z_2$ negativos de lado 4 con $a m_r\Delta x\simeq 7$–9: los núcleos no estaban resueltos. Aquí se resuelven, en parches de la misma caja, para saber:

1. si cada contorno persistente rodea de verdad un núcleo de cuerda (O1);
2. cuánta longitud de cuerda hay, en dos refinamientos, y qué $\xi$ tiene la red al nacer (O2);
3. si eso cae dentro de lo que cubre U67c, que es el eslabón con la abundancia (O5).

## Modelo (idéntico a U72)

Acción tensorial de U67 con las constantes de `audit/puente_mappa/seed.py`: $F=0,5F_0$, fondo de materia $a=(\tau/2)^2$, $\xi_Q R=\tfrac34H^2$, sin drenaje, caja $L=64$, semillas 1049 y 2081, $m_r=1,0546$ en unidades del kernel. Con eso, $a m_r = 7,98$ en $\tau=5,5$; 11,14 en $\tau=6,5$ ($\ell=3,59$).

## Método: parches causales

Una malla uniforme con $a m_r\Delta x\le0,5$ en toda la caja pide ≈1 500 nodos por lado (U72). Se usa en su lugar un **zoom causal**:

1. **Arranque grueso.** Se evoluciona la caja entera como en U72 hasta $\tau_s$, en $N=128$ y $N=192$ ($\Delta\tau=0,025$).
2. **Parche.** Un cubo de lado $S$ se rellena en malla fina con la interpolación de Fourier exacta del campo $N=192$ en $\tau_s$ (Q y momento). Se evoluciona con la misma acción y el mismo integrador hasta $\tau_e=6,5$, con $\Delta\tau=\min(\Delta x/5,\ 0,025)$ y contorno periódico del parche (no físico). Salidas en $\tau=6,0$, 6,25 y 6,5; los veredictos usan solo 6,5.
3. **Región válida.** Solo se mide en el cubo interior que el contorno no puede alcanzar: a cada lado se descuenta $(\tau-\tau_s)+0,5$ (velocidad de la luz 1 en $\tau$, más un margen). Con $\tau_s=5,5$ y $S=11$, el interior en $\tau_e$ es de lado 8.
4. **Dos refinamientos** por parche: $a m_r\Delta x\le1,0$ y $\le0,5$ en $\tau_e$. Para que las caras de U72 y los bordes de las teselas caigan en nodos, $\Delta x=4/48$ y $4/96$ ($a m_r\Delta x=0,93$ y 0,46; $N_p=132$ y 264 para $S=11$).

### Supuestos marcados

- **S1.** El campo grueso en $\tau_s$ es una condición inicial válida porque todavía no hay núcleos (sin orden extendido en U72 antes de 6,25). Lo comprueba G1.
- **S2.** El margen de 0,5 basta para que el error del contorno del parche no entre en la región válida (la propagación numérica del salto a saltos no es estrictamente causal). Lo comprueba G2.
- **S3.** La longitud se mide con el estimador de `network/lattice.py`: $L_c=\tfrac23\,n_{\rm plaq}\,\Delta x$, con las plaquetas finas de holonomía $-1$.
- **S4.** $\xi$ se da en la convención de la red a igual $H$ (la de U67c y U19b): $\xi_H = \rho_\ell/(4\mu H^2) = L_c\,\tau^2/(16\,V_c)$. Se registra también $\xi_t=L_c\tau^2/(9V_c)$, con el tiempo cósmico de materia ($\xi_t=1,78\,\xi_H$).
- **S5.** Los parches de muestreo (O2) son teselas de la caja elegidas al azar sin reemplazo, con un generador de semilla fija. La incertidumbre sale de un bootstrap sobre teselas.

## Filas

| Fila | Semilla | Qué | Parches | Interior en $\tau_e$ | Refinamientos |
|---|---:|---|---:|---:|---|
| G-grueso | 1049, 2081 | caja entera hasta 5,5 (o 5,0) | — | — | $N=128$, 192 |
| T | 1049 | teselas al azar (interior 8 sobre una partición de la caja en 8³ teselas) | 32 | 8 | 1,0 y 0,5 |
| T2 | 2081 | ídem | 16 | 8 | 1,0 y 0,5 |
| K | 1049 | centrados en caras persistentes de la ventana 6,50–7,00 de U72 (8 de las 434, al azar) | 8 | 4 ($S=7$) | 1,0 y 0,5 |
| Z | 1049 | 4 teselas de T con margen +1 a cada lado ($S=13$) | 4 | 8 | 0,5 |
| C | — | controles sintéticos en malla fina | — | — | 0,5 |

La selección usa `numpy.random.default_rng(20261208)`, en el orden T, T2, K. `u73.py g1` escribe `results/u73/parches.json` con la lista completa antes de evolucionar ningún parche. El bootstrap de O2 usa `default_rng(73)`.

## Puertas

- **G0 · controles.** Interpolación de Fourier exacta en un modo de la caja (error < $10^{-10}$); vacío con perturbación → 0 plaquetas; par de cuerdas rectas a lo largo de $z$ (el `sintetico` de U72, $N=96$) → exactamente $2N$ plaquetas; anillo de radio $R=2$ con orientación al azar y director de media vuelta → $L_c$ a menos del 15 % de $2\pi R$.
- **G1 · arranque convergido.** $\|Q_{192}-Q_{128}\|_2/\|Q_{192}-X_0\|_2<0,05$ en $\tau_s$, comparando en la malla 128 por remuestreo espectral, para las dos semillas. Escalera: $\tau_s=5,5$; si falla, 5,0 (con $S=12$ y $\Delta\tau=1,5$); si falla también, **INCONCLUSO**.
- **G2 · causalidad.** En las 4 teselas de Z (las cuatro primeras de T, en $\Delta x=4/96$), la suma de $L_c$ en el mismo interior difiere menos de un 5 % de la de T, y el índice de Jaccard entre los conjuntos de plaquetas negativas es ≥ 0,9. Si ambas longitudes son cero, la primera condición se da por cumplida.
- **G3 · convergencia de la longitud.** $\big|\sum L_c(0,5)-\sum L_c(1,0)\big|/\sum L_c(0,5)\le0,10$ sobre las teselas de T. Si falla: **LONGITUD NO CONVERGIDA**, se publican los números sin veredicto de $\xi$.
- **G4.** Campos finitos en todas las filas y llegada a $\tau_e$.

## Observables y veredictos

- **O1 · núcleos (fila K).** En $\tau=6,5$, en $a m_r\Delta x=0,5$, el número de cruces finos de cuerda a través de la cara de lado 4 de U72 tiene que ser impar. Se registra además el radio donde la brecha cae a la mitad, en unidades de $1/(a m_r)$. **NÚCLEOS RESUELTOS** si al menos 7 de 8 caras son impares y pasa G3; si no, **CONTORNOS SIN NÚCLEO COMÚN**.
- **O2 · densidad al nacer (fila T).** $\xi_H(\tau_e)$ = media sobre teselas, con intervalo del 68 % por bootstrap (10 000 remuestreos):
  - **NACIMIENTO DISPERSO** si el extremo superior es ≤ 0,15 (compatible con la estimación lineal de U67c, 0,05);
  - **NACIMIENTO DENSO** si el extremo inferior es ≥ 0,30 (cerca de la red de producción, ξ ≈ 0,59 en ℓ = 3,4);
  - **INTERMEDIO** en otro caso.
- **O3 · segunda semilla (T2).** Informativo: $\xi_H$ de 2081 frente a 1049, con sus intervalos.
- **O4 · emisión.** Informativo, sin veredicto. En el interior de T: energía en modos de Goldstone (rotaciones del director) a distancia $>4/(a m_r)$ de los núcleos frente a la energía en los núcleos, y su espectro en $2\pi/8\le k\le\pi/\Delta x$. Un parche de lado 8 no ve $k\sim aH\approx0,3$, así que **no da el exponente espectral que usa la cadena**; esa medida queda fuera de esta ficha.
- **O5 · conexión con la abundancia.** U67c (OLVIDA) cubre redes que nacen con $\xi\ge0,05$ en ℓ ≈ 3,4. Si O2 da DISPERSO, INTERMEDIO o DENSO con $\xi_H\ge0,02$, la abundancia de la cadena no cambia y el eslabón 6→7 gana una medida de nacimiento resuelta. Si $\xi_H<0,02$, se informa **FUERA DE LO CUBIERTO POR U67c** y no se toca el contrato. En ningún caso esta ficha modifica `chain/u_contract.py`.

El veredicto global se compone de O1 y O2 (por ejemplo «NÚCLEOS RESUELTOS · NACIMIENTO DISPERSO»), o es INCONCLUSO o LONGITUD NO CONVERGIDA según las puertas.

## Coste

Medido en la nube (4 hilos): 0,26 µs por nodo y paso.

| Fila | Por parche | Total |
|---|---|---|
| G-grueso | ≈ 2 min | ≈ 5 min |
| T (0,5 / 1,0) | ≈ 7 min / 0,5 min, ≈ 1 GB por campo | ≈ 4 h |
| T2 | ídem | ≈ 2 h |
| K | ≈ 2 min | ≈ 15 min |
| Z | ≈ 12 min | ≈ 50 min |

Total ≈ 8 h en la nube, con un productor que salta los parches ya hechos (`nohup`, `produce.out`). En WSL, ≈ 2 h (los parches de $S=11$ tienen 264³ nodos, no 246³). La memoria máxima, ≈ 8 GB, cabe en ambos.

## Ejecución (WSL)

Desde la raíz del repositorio, con `torch` y `scipy` instalados:

~~~text
mkdir -p results/u73
nohup sh -c 'python -B audit/puente_mappa/u73.py controles && python -B audit/puente_mappa/u73.py grueso && python -B audit/puente_mappa/u73.py g1 && python -B audit/puente_mappa/u73.py parches --hilos 22 && python -B audit/puente_mappa/leer_u73.py' > results/u73/produce.out 2>&1 &
~~~

El productor salta los parches que ya tienen su JSON con `completo`; tras un corte basta relanzar la misma línea y anotarlo en `produce.out`. Los campos gruesos (`results/u73/grueso/`, ≈ 2 GB) no se versionan.

## Salidas

- Código en `audit/puente_mappa/u73.py` y `leer_u73.py`, sin tocar `u72.py`: reutiliza `TensorQ`, `Semilla`, `fondo` y `sintetico`.
- Datos en `results/u7?/`, un JSON por parche y la lectura con los veredictos.
- Informe en `docs/informes/`.
- No se tocan los resultados de U67, U67c ni U72, ni el contrato.


## Nota del 2026-12-08 20:39:58 +01:00 (Madrid) · correcciones de código antes de ejecutar

Tras la revisión de Codex (PR 118), y sin haber ejecutado ninguna fila, se corrigen tres errores de código. Las filas, las puertas, los umbrales y los veredictos no cambian.
- **O4 medía todos los modos del tensor, no los de Goldstone.** Ahora proyecta la velocidad y el gradiente sobre las rotaciones del director, =wn^T+nw^T$ con =(1-nn^T)\,X\,n$, como `network/kern.c:tangent_velocity`. Registra la energía total y la de Goldstone, y el espectro de la velocidad de Goldstone.
- **La normalización mezclaba la energía cinética conforme con la de gradiente física.** Ahora las dos son físicas: $\tfrac12|p|^2/a^6$ y $\tfrac12|\Delta Q|^2/(a\Delta x)^2$.
- **La medida usaba copias en float64 de todo el parche.** Ahora se hace por lonchas y solo en el interior. Pico medido en la nube con 64^3$: 7,7 GB en la evolución y 4,8 GB en la medida.
- **La lectura podía escribir infinito en G2 y G3** y fallar al guardar. Ahora una diferencia relativa indefinida se escribe como `null` y la puerta falla, de modo que el veredicto sale INCONCLUSO o LONGITUD NO CONVERGIDA.

## Nota del 2026-12-08 20:43:18 +01:00 (Madrid) · espectro de O4 invariante bajo n → −n

Segunda revisión de Codex (PR 119), todavía sin ejecutar ninguna fila. El espectro de O4 se calcula ahora sobre el tensor $G=wn^T+nw^T$, que no depende del signo elegido para el director, y no sobre $w$, que sí cambia de signo. Comprobado: invertir al azar el signo de $n$ deja el espectro y las energías idénticos. Los criterios no cambian.


## Enmienda del 2026-12-09 00:48:23 +01:00 (Madrid) · interpretación de O5

Escrita con U73 en marcha en WSL. Claude no ha visto ningún resultado. La revisión de Codex que la motiva miró los parches ya terminados en ese momento, 52 de 116: las 8 caras de K daban paridad impar en la malla fina, y G2 y G3 seguían pendientes. Codex no informó de ningún valor de ξ.

Codex señaló dos fallos en O5:
- **El umbral no cuadraba con la cobertura declarada.** La ficha decía que U67c cubre los nacimientos con ξ ≥ 0,05, pero daba la abundancia por cubierta desde ξ_H = 0,02. El tramo de 0,02 a 0,05 es una extrapolación de U67c que no estaba declarada como tal.
- **O5 se publicaba aunque fallaran G2 o G3.** En ese caso el veredicto global es INCONCLUSO o LONGITUD NO CONVERGIDA, pero O5 seguía afirmando que la abundancia no cambia.

O5 queda así, sobre el ξ_H central de O2:
- **SIN INTERPRETAR** si falla G2 o G3;
- **CUBIERTO POR U67c** si ξ_H ≥ 0,05;
- **CUBIERTO SOLO POR EXTRAPOLACIÓN DE U67c** si 0,02 ≤ ξ_H < 0,05. Es un supuesto adicional (S6): el ritmo de cierre de U67c, τ_ℓ = 2,46 ± 0,34, vale también para un déficit algo mayor que el que midió;
- **FUERA DE LO CUBIERTO POR U67c** si ξ_H < 0,02.

O1, O2, las puertas y el veredicto global no cambian. `leer_u73.py` solo lee los JSON de los parches, así que se puede volver a ejecutar cuando termine la producción sin repetir ningún cálculo.
