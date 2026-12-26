// Mismos criterios que Tests/ModelRegression (C#): el modelo del visualizador debe reproducir las
// trazas del modelo original de MATLAB.
import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import csv from '../src/datos/datosMedidos.js';
import { crearParametros, N_CAPTADOR, N_SISTEMA, GEOMETRIA } from '../src/modelo/parametros.js';
import { anguloDiario, calcularOptica } from '../src/modelo/optica.js';
import { densidad, calorEspecifico } from '../src/modelo/termico.js';
import { Simulacion, leerMedidas, simularDia } from '../src/modelo/simulacion.js';

const datos = f => fs.readFileSync(new URL(`../../FSCmodelUnity/Assets/DataFiles/${f}`, import.meta.url), 'utf8');
const columna = f => datos(f).trim().split(/\r?\n/).map(l => Number(l.split(',')[0]));
const medidas = leerMedidas(csv);

test('la copia de datosMedidos.csv está al día', () => {
  assert.deepEqual(medidas, leerMedidas(datos('datosMedidos.csv').replace(/^\uFEFF/, '')));
});

test('factor de sombra y temperaturas de la óptica legacy iguales a las trazas de MATLAB', () => {
  const fs_ = columna('Factorsombra.csv'), tf = columna('TactualFluido.csv').slice(1);
  const tm = columna('TactualMetal.csv').slice(N_SISTEMA);
  const s = new Simulacion(medidas, crearParametros({ opticaLegacy: true }));
  let distintos = 0;
  const err = { tf: [0, 0], tm: [0, 0] };
  const anotar = (e, d) => { e[0] += d * d; e[1] = Math.max(e[1], Math.abs(d)); };
  for (let i = 0; i < fs_.length; i++) {
    s.paso();
    if (Math.abs(Number(s.optica.factor.toFixed(4)) - fs_[i]) > 1e-9) distintos++;
    if (i < tf.length) anotar(err.tf, s.Tf[N_CAPTADOR - 1] - tf[i]);
    if (i < tm.length) anotar(err.tm, s.Tm[N_CAPTADOR - 1] - tm[i]);
  }
  assert.equal(distintos, 0);
  const rmse = (e, n) => Math.sqrt(e[0] / n);
  assert.ok(rmse(err.tf, tf.length) < 0.01 && err.tf[1] < 0.05, `fluido ${rmse(err.tf, tf.length)} / ${err.tf[1]}`);
  assert.ok(rmse(err.tm, tm.length) < 0.05 && err.tm[1] < 0.2, `metal ${rmse(err.tm, tm.length)} / ${err.tm[1]}`);
});

test('el día completo termina, sin NaN y cerca de las medidas de la planta', async () => {
  const r = await simularDia(medidas, crearParametros());
  assert.equal(r.n, Math.ceil(100561 / 40));
  for (const v of [r.Tf, r.Tm, r.absorbida, r.util]) assert.ok(v.every(Number.isFinite));
  assert.ok(r.rmse < 0.65, `RMSE ${r.rmse}`);
  assert.equal(r.fraccionEnfocada, 1);
  assert.ok(r.enfoque.every(v => v === 1));
  // Balance del día: absorbida = pérdidas + fluido + calor acumulado. El primer metro no aporta (el
  // modelo impone ahí la temperatura de entrada), de ahí el factor 63/64.
  const media = v => v.reduce((a, b) => a + b, 0) / r.n, { p } = r;
  let acumulado = 0;
  for (let i = 0; i < N_CAPTADOR; i++) {
    const f = (r.n - 1) * N_SISTEMA + i, t = (r.Tf[f] + r.Tf[i]) / 2;
    acumulado += p.Am * p.pm * p.Cm * (r.Tm[f] - r.Tm[i]) + p.Af * densidad(t) * calorEspecifico(t) * (r.Tf[f] - r.Tf[i]);
  }
  acumulado /= 1000 * r.n * r.segundosFotograma;
  const neta = (media(r.absorbida) - media(r.perdidas)) * 63 / 64, util = media(r.util);
  assert.ok(Math.abs(util + acumulado - neta) / neta < 0.01, `útil ${util} + acumulado ${acumulado}, neta ${neta} kW`);
});

test('con mucho sol y poco caudal se alcanza el límite de 180 ºC y se desenfoca', async () => {
  const r = await simularDia(medidas, crearParametros({ factorIrradiancia: 1.2, factorCaudal: 0.3 }));
  assert.ok(r.fraccionEnfocada < 1);
  assert.ok(Math.max(...r.salida) < 185);
});

test('la inclinación de cada fila refleja el sol en el tubo', () => {
  const ang = anguloDiario(2009, 6, 29), { XE, alturaTubo: Y } = GEOMETRIA;
  const desvio = (o, j) => {                       // distancia al tubo del rayo reflejado, a su altura
    const n = [Math.sin(o.inclinacion[j]), Math.cos(o.inclinacion[j])], [sx, sy] = o.sol;
    const d = 2 * (n[0] * sx + n[1] * sy), r = [d * n[0] - sx, d * n[1] - sy];
    return Math.abs(XE[j] + r[0] / r[1] * Y);
  };
  for (const ts of [9.6, 11, 12.2, 14, 15.5]) {
    const o = calcularOptica(ts, ang, crearParametros());
    assert.equal(o.solAlNorte, false);
    XE.forEach((_, j) => assert.ok(desvio(o, j) < 1e-9, `ts ${ts}, fila ${j + 1}`));
  }
  // Primera hora de datos: el sol está al norte del eje y la óptica legacy apunta mal las filas 1 a 6.
  const legacy = calcularOptica(8.6, ang, crearParametros({ opticaLegacy: true }));
  assert.ok(legacy.solAlNorte && desvio(legacy, 0) > 1);
  for (const ts of [6, 8.6, 9.3, 18]) {
    const o = calcularOptica(ts, ang, crearParametros());
    assert.ok(o.solAlNorte);
    XE.forEach((_, j) => assert.ok(desvio(o, j) < 1e-9, `ts ${ts}, fila ${j + 1}`));
  }
});

test('la corrección solo actúa con el sol al norte del eje, y sin saltos', () => {
  const ang = anguloDiario(2009, 6, 29), legacy = crearParametros({ opticaLegacy: true }), p = crearParametros();
  let previo = null;
  for (let ts = 8.5; ts < 15.6; ts += 1 / 360) {
    const o = calcularOptica(ts, ang, p);
    if (!o.solAlNorte) assert.deepEqual(o, calcularOptica(ts, ang, legacy));
    if (previo !== null) assert.ok(Math.abs(o.factor - previo) < 0.005, `salto en ${ts}`);
    previo = o.factor;
  }
});
