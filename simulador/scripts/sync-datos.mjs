// Copia las medidas de la planta (Unity/Assets/DataFiles/datosMedidos.csv) a un módulo JS, para que
// el visualizador funcione también como fichero único, sin servidor. Uso: npm run sync-datos
import fs from 'node:fs';
const origen = new URL('../../FSCmodelUnity/Assets/DataFiles/datosMedidos.csv', import.meta.url);
const destino = new URL('../src/datos/datosMedidos.js', import.meta.url);
const csv = fs.readFileSync(origen, 'utf8').replace(/^\uFEFF/, '').replace(/\r\n/g, '\n').trim();
fs.writeFileSync(destino, `// GENERADO por scripts/sync-datos.mjs a partir de datosMedidos.csv. No editar a mano.\n`
  + `// Columnas: hora [h], caudal [m3/h], T entrada [ºC], T salida [ºC], (sin uso), irradiancia [W/m2], T ambiente [ºC]\n`
  + `export default \`${csv}\n\`;\n`);
console.log(`${csv.split('\n').length} medidas copiadas`);
