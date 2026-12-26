# Visualizador 3D del captador Fresnel

Muestra en 3D lo que calcula FSCmodel: el recorrido del sol, el giro de las 11 filas de espejos, los rayos
reflejados y la temperatura metro a metro del tubo absorbedor y de la tubería. Ejecuta en el navegador el
mismo modelo óptico y térmico que los scripts de Unity, con las medidas del 29/06/2009.

![Vista general](docs/captura.png)

## Ejecutar

Solo hace falta Node.js ≥ 18. No hay dependencias que instalar (Three.js va incluido en `vendor/`).

```bash
cd simulador
node scripts/serve.mjs     # http://localhost:8080/
npm test                   # validación contra las trazas de MATLAB
npm run empaquetar         # dist/captador-fresnel.html: un solo fichero que se abre con doble clic
npm run sync-datos         # si cambia datosMedidos.csv
```

## Uso

- **Línea de tiempo**: arrastra sobre la gráfica para ir a cualquier hora. Espacio reproduce o pausa y las flechas avanzan o retroceden un minuto.
- **Vistas**: General, Sección (mirando a lo largo del tubo), Receptor, Planta y Tubería. Con el ratón se gira, desplaza y acerca.
- **Rayos**: en naranja los que llegan al receptor y en magenta los que no. Un clic en un espejo deja solo los de su fila.
- **Color**: temperatura del fluido o del metal. La escala se ajusta al instante o al día completo.
- **¿Y si…?**: cambia irradiancia, caudal, temperatura de entrada, limpieza o fecha. Se vuelve a simular el día y se compara con el caso base. La casilla «Óptica original (legacy)» usa el cálculo de MATLAB sin corregir.

## Estructura

| Carpeta | Contenido |
|---|---|
| `src/modelo/` | Traslado a JavaScript de `Fresnel.cs`, `FresnelSupport.cs` y `Simulacion.cs`; no depende del navegador |
| `src/ui/` | Escena 3D (`escena.js`), gráficas y mandos |
| `src/datos/` | Copia generada de `datosMedidos.csv` |
| `tests/` | Pruebas del modelo |

Qué es modelo, qué es ilustrativo y las limitaciones encontradas: [docs/MODELO.md](docs/MODELO.md).
