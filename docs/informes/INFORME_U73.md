# INFORME U73 · Los contornos de U72 rodean núcleos resueltos, y la red nace con ξ ≈ 0,05

2026-12-09 11:05:33 +01:00 (Madrid). [Preregistro, con sus notas y la enmienda de O5](../preregistros/ESPEC_U73.md) · [Informe U72](INFORME_U72.md) · [Informe U67c](INFORME_U67c.md)

## Resultado principal

**NÚCLEOS RESUELTOS · NACIMIENTO DISPERSO.** Pasan todas las puertas.

- **O1.** Las 8 caras persistentes de U72 elegidas al azar rodean exactamente un núcleo de cuerda resuelto. Lo hacen en los dos refinamientos, $a m_r\Delta x = 0{,}93$ y $0{,}46$.
- **O2.** En $\ell = 3{,}59$ ($\tau = 6{,}5$), la red de la semilla 1049 tiene $\xi_H = 0{,}055$, con intervalo del 68 % $[0{,}047,\ 0{,}062]$. Es lo que estimaba U67c con la teoría lineal: $\xi \approx 0{,}05$ en $\ell \approx 3{,}4$.
- **O5.** Con la enmienda (solo si pasan G2 y G3; $\xi_H \ge 0{,}05$), el nacimiento queda **cubierto por U67c (OLVIDA)**: la abundancia de la cadena no cambia.

Es la primera medida de la densidad de la red al nacer con núcleos resueltos. Hasta ahora, ese dato de la cadena era una estimación lineal.

## Puertas

| Puerta | Criterio | Medida | |
|---|---|---|---|
| G0 · controles | interpolación < 10⁻¹⁰; vacío 0; par recto 2N; anillo ±15 % | 1,4×10⁻¹⁵; 0; 192 = 2·96; −6,6 % | pasa |
| G1 · arranque | ‖Q₁₉₂ − Q₁₂₈‖/‖Q₁₉₂ − X₀‖ < 0,05 en τ_s = 5,5 | 2,9×10⁻⁴ (1049) y 2,7×10⁻⁴ (2081) | pasa en el primer peldaño |
| G2 · causalidad | ΔL < 5 % y Jaccard ≥ 0,9 con el margen +1 | L idéntica (45,64 frente a 45,64), Jaccard 1,000 | pasa |
| G3 · convergencia | ΔL ≤ 10 % entre a m_r Δx = 0,93 y 0,46 | 333,7 frente a 330,8: 0,9 % | pasa |
| G4 | campos finitos, 116 de 116 parches | sí | pasa |

## Núcleos (O1)

En las 8 caras de lado 4 tomadas de los 434 contornos persistentes de U72, la malla fina da **un solo cruce de cuerda** por cara, con la holonomía del borde fino negativa. Pasa lo mismo en los dos refinamientos. El mínimo de la brecha dentro de la cara es 0,005–0,028, frente a una mediana de 1,10 en las teselas: el núcleo es un cero real de la brecha, no un hueco del muestreo.

El radio donde la brecha recupera la mitad de su mediana es $r_{1/2}\,a m_r = 3{,}6$–$7{,}9$ (mediana ≈ 5). El núcleo es unas cinco veces más ancho que $1/(a m_r)$, la escala de la masa del quintete con la que se fijó la resolución. La ficha no tiene un criterio para este número y aquí solo se registra. Una lectura posible es que el núcleo lo fija un modo más ligero que el quintete, o la relajación de los autovalores de $Q$ alrededor de la degeneración. Esta última es justo lo que distingue a $Q$ del modelo sigma de RP³ a cuatro derivadas (H-16 del registro transversal). Para separar esas lecturas haría falta un perfil radial con su propia ficha.

## Densidad al nacer (O2, O3)

$\xi_H$ es la convención de la red a igual $H$, $\xi_H = L_c\tau^2/(16V_c)$. En la convención del tiempo cósmico de materia, $\xi_t = 1{,}78\,\xi_H$.

| τ | ℓ | ξ_H · 1049 (32 teselas) | ξ_H · 2081 (16 teselas) |
|---:|---:|---:|---:|
| 6,00 | 3,35 | 0,045 | 0,054 |
| 6,25 | 3,47 | 0,049 | 0,059 |
| **6,50** | **3,59** | **0,055** [0,047; 0,062] | 0,065 [0,057; 0,074] |

Los dos refinamientos dan la misma tabla a menos de un 1 %: con a m_r Δx = 0,93, ξ_H = 0,055 en τ = 6,5. La densidad crece despacio en la ventana. La segunda semilla da un 20 % más, con intervalos que casi se tocan. Es la dispersión esperable de una caja que contiene unas cinco separaciones entre cuerdas. En cada semilla, una tesela de cada 32 (o de cada 16) no contiene cuerda.

**Frente a U67c.** U67c estimaba con la teoría lineal ξ ≈ 0,05 en ℓ ≈ 3,4. Aquí sale ξ_H = 0,045–0,049 entre ℓ = 3,35 y 3,47. La estimación lineal acierta a un 10 %.

## Conexión con la abundancia (O5)

El ξ_H central (0,055) está por encima del límite de 0,05 que respalda U67c. Por eso el veredicto, según la enmienda, es **CUBIERTO POR U67c**. Dos salvedades:
- el extremo inferior del intervalo (0,047) cae un poco por debajo de 0,05;
- en ℓ = 3,35–3,47 la red tiene ξ_H ≈ 0,045–0,049, un 2–10 % por debajo del arranque de U67c.

Un déficit así de poco mayor queda dentro de la extrapolación que U67c ya publica: su veredicto OLVIDA deja como mucho un 2 % de déficit en el colapso partiendo de ξ = 0,05. Con todo, el veredicto de O5 descansa en el valor central, como fija la enmienda. **No cambia ningún número de la cadena ni del contrato.**

## Emisión (O4, informativa)

En las teselas de la semilla 1049, en τ = 6,5:
- **Cerca de los núcleos** (distancia ≤ 4/(a m_r)) está el 0,9 % de los nodos y el 0,45 % de la energía de gradiente y cinética. La densidad de energía allí es la mitad que lejos.
- **Lejos de los núcleos,** solo el 2,4 % de la energía está en modos de Goldstone, las rotaciones del director. El resto son oscilaciones masivas de $Q$, que siguen sonando tras el ordenamiento. Cerca de los núcleos, la fracción de Goldstone es del 12 %.

En el nacimiento, la energía del campo todavía no está dominada por las cuerdas ni por su radiación de Goldstone. Como ya avisaba la ficha, un parche de lado 8 no ve k ~ aH, así que esto no da el exponente espectral que usa la cadena. Los espectros están en los JSON de cada parche (`espectro_goldstone_lejos`).

## Qué añade a la cadena

- **El eslabón 6→7 tiene ahora una medida del nacimiento de la red con núcleos resueltos.** Los contornos de U72 son cuerdas de verdad. Su densidad inicial coincide con la estimación lineal que usaba U67c, y el veredicto OLVIDA de U67c la cubre.
- **Siguen abiertos:**
  - la emisión a escala de Hubble y su exponente;
  - el perfil del núcleo y su relación con H-16;
  - la evolución de la red más allá de τ = 6,5 con núcleos resueltos.

  La red de producción (U19b, U24) empieza más tarde y con ξ ≈ 0,5.

## Ejecución y coste

- **Dónde y cuánto.** Corrió en WSL desde el 8 de diciembre a las 20:55 hasta el 9 de diciembre hacia las 10:35 (Madrid), unas 13,7 h, sin cortes (`produce.out`). Es unas siete veces más de lo previsto en la ficha (≈ 2 h). El kernel de PyTorch apenas escala de 4 a 22 hilos: un parche de 264³ tardó de media 814 s, frente a los ≈ 7 min estimados con 4 hilos en la nube.
- **Correcciones antes de ejecutar.** Antes de la producción se corrigieron cuatro errores de código y uno del espectro de O4 (notas fechadas del ESPEC; PR 118 y 119).
- **La lectura** se repitió con el lector enmendado (PR 127) y da lo mismo que la lectura hecha en WSL.
- **Datos.** Están en `results/u73/`. Los campos gruesos (≈ 2 GB) no se versionan; se regeneran con `u73.py grueso`.

~~~text
python3 -B audit/puente_mappa/u73.py controles
python3 -B audit/puente_mappa/u73.py grueso
python3 -B audit/puente_mappa/u73.py g1
python3 -B audit/puente_mappa/u73.py parches --hilos 22
python3 -B audit/puente_mappa/leer_u73.py
~~~
