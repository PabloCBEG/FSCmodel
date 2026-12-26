# Del modelo a la escena

## Correspondencia

| En pantalla | Origen |
|---|---|
| Posición del sol | `CalculoHoraSolar` y `CalculoAzimut` |
| Giro de cada fila | `CalculoInclinacionEspejos` |
| Factor óptico | `eficienciaGeoYSombras` (`Factorsombra`) |
| Color del tubo y la tubería | `Tf` o `Tm`, 254 trozos de 1 m |
| Rayos | Reflexión geométrica en el centro de cada espejo, con la inclinación del modelo |
| Desenfoque | `Porcentajetubo`: potencia nula si la salida supera 180 ºC |

El modelo usa un triedro a izquierdas (x hacia el sur, y arriba, z hacia el este). Three.js usa uno a
derechas, y por eso la escena invierte z.

## Validación

`npm test` aplica los mismos criterios que `Tests/ModelRegression`. Con la óptica legacy, factor de sombra igual al de MATLAB con
4 decimales, y temperaturas de salida del fluido y del metal dentro de 0,01 y 0,05 ºC RMSE. También cierra
el balance de energía del día dentro del 1 %. Al crearlo se comparó además la temperatura de salida con la
versión en C# en los 100 561 pasos, con la óptica corregida y con la legacy: diferencia máxima de 6·10⁻¹⁴ ºC.

## Qué es ilustrativo

- El trazado de la tubería. El modelo solo dice que hay 190 m tras el captador.
- El sentido del flujo (de oeste a este) y la estructura metálica.
- Los diámetros dibujados de los tubos, ampliados para que se vean.
- El tamaño del recorrido del sol. Su dirección sí es la del modelo.
- La velocidad de los anillos blancos es la del fluido con ×1; al acelerar la simulación se limita a 6 veces.

Desde el metro 135 el modelo no integra la temperatura del metal, así que en modo «Metal» se pinta en gris.
El modelo reparte por igual en todo el tubo la pérdida del extremo sin iluminar; los rayos la muestran donde ocurre.

## Sol al norte del eje

El eje transversal del captador está girado 12º respecto al sur. En verano, a primera hora, el sol queda al
norte del eje longitudinal. Entonces `gamma = Atan(i2d[1]/i2d[0])` da un ángulo negativo en lugar de uno
mayor de 90º. Como consecuencia, el modelo original de MATLAB:

- orienta mal las filas 1 a 6;
- calcula sombras entre filas que no existen;
- da un factor óptico de 0,45 a 0,68, que salta a 0,95 cuando el sol cruza el eje.

En los datos del 29/06/2009 ocurre desde las 11:00 hasta las 11:53. `Factorsombra.csv` contiene el error.

**Corrección.** El campo de espejos es simétrico respecto al tubo. Con el sol al norte se resuelve el caso
simétrico, con el sol reflejado al otro lado. El factor pasa a ir de 0,93 a 0,95, sin salto. Con el sol al sur
el resultado no cambia. Está aplicada en C# (`CalculoVectorPosicion2DEspejos`) y en el visualizador.

**Legacy.** El cálculo original se conserva para comparar con MATLAB: `Fresnel.opticaLegacy` en C# (casilla
`Optica Legacy` del componente `Simulacion`) y la casilla «Óptica original (legacy)» en el visualizador.

| RMSE frente a la salida medida | Legacy | Corregida |
|---|---|---|
| Hasta que el sol cruza el eje | 1,28 ºC | 0,80 ºC |
| Día completo | 0,71 ºC | 0,62 ºC |

El sesgo de ese tramo pasa de −1,25 a +0,71 ºC: la corrección mejora el ajuste, pero no lo hace perfecto.
