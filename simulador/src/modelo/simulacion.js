// Bucle de simulación (Simulacion.cs) y registro de resultados para reproducirlos en 3D.
import { N_SISTEMA, N_CAPTADOR, PASOS_OPTICA, GEOMETRIA, crearParametros } from './parametros.js';
import { anguloDiario, horaSolar, calcularOptica } from './optica.js';
import { pasoTermico, perdidasCaptador, densidad, calorEspecifico } from './termico.js';

export function leerMedidas(csv) {
  const filas = csv.trim().split(/\r?\n/).map(l => l.split(',').map(Number));
  if (filas.length < 2 || filas.some(f => f.length < 7 || f.some(Number.isNaN)))
    throw new Error('El fichero de medidas debe tener al menos 2 filas de 7 columnas numéricas');
  const col = i => filas.map(f => f[i]);
  return { hora: col(0), caudal: col(1), entrada: col(2), salida: col(3), irradiancia: col(5), ambiente: col(6) };
}

/** Valor interpolado de una serie en el paso j, como Fresnel.Interpola (sin crear el vector). */
export function interpolar(serie, j, porMedida) {
  const i = Math.floor(j / porMedida), r = j % porMedida;
  return r === 0 ? serie[i] : serie[i] + (serie[i + 1] - serie[i]) / porMedida * r;
}

export class Simulacion {
  constructor(medidas, p = crearParametros()) {
    this.m = medidas; this.p = p;
    this.porMedida = Math.ceil(p.segundosMedida / p.tint);
    this.total = (medidas.hora.length - 1) * this.porMedida + 1;
    this.ang = anguloDiario(p.anyo, p.mes, p.dia);
    this.Tf = new Float64Array(N_SISTEMA).fill(medidas.entrada[0] + p.deltaEntrada);
    this.Tm = this.Tf.map(t => t + 7);
    this.hora = Math.floor(medidas.hora[0]);
    this.minuto = Math.floor(Math.abs(medidas.hora[0] - Math.trunc(medidas.hora[0])) * 60);
    this.j = 0; this.optica = null; this.enfoque = 1;
  }

  entradas(j) {
    const { m, p, porMedida: k } = this;
    return {
      entrada: interpolar(m.entrada, j, k) + p.deltaEntrada,
      irradiancia: interpolar(m.irradiancia, j, k) * p.factorIrradiancia,
      ambiente: interpolar(m.ambiente, j, k),
      caudal: Math.max(0, interpolar(m.caudal, j, k) * p.factorCaudal),
    };
  }

  /** Condiciones de contorno y óptica del paso actual, antes de integrar. */
  preparar() {
    const { p, j } = this, e = this.e = this.entradas(j);
    this.Tf[0] = e.entrada;
    this.enfoque = this.Tf[N_CAPTADOR - 1] > p.tMaxSalida ? 0 : 1;
    if (j % PASOS_OPTICA === 0) {
      this.optica = calcularOptica(horaSolar(this.hora, this.minuto, p.mes, this.ang, p.longitud), this.ang, p);
      this.minuto += PASOS_OPTICA * p.tint / 60;
      if (this.minuto >= 60) { this.minuto -= 60; this.hora = (this.hora + 1) % 24; }
    }
    this.potencia = e.irradiancia * p.G * p.eficiencia * this.optica.factor * this.enfoque;
  }

  integrar() {
    pasoTermico(this.Tm, this.Tf, this.e.ambiente, this.potencia, this.e.caudal, this.p);
    this.j++;
  }

  paso() { this.preparar(); this.integrar(); }
}

const CANALES = ['entrada', 'salida', 'medida', 'irradiancia', 'ambiente', 'caudal', 'factor', 'enfoque',
  'solar', 'absorbida', 'perdidas', 'util'];

/**
 * Simula el día completo y guarda un fotograma cada 10 s (cada actualización de la óptica).
 * Cede el hilo periódicamente; `cancelado()` permite abandonarla si cambian los parámetros.
 */
export async function simularDia(medidas, p, { progreso, cancelado, msBloque = 24 } = {}) {
  const s = new Simulacion(medidas, p);
  const n = Math.ceil(s.total / PASOS_OPTICA);
  const r = { n, p, ang: s.ang, horaInicio: medidas.hora[0], segundosFotograma: PASOS_OPTICA * p.tint,
    Tf: new Float32Array(n * N_SISTEMA), Tm: new Float32Array(n * N_SISTEMA), optica: new Array(n) };
  for (const c of CANALES) r[c] = new Float32Array(n);
  let error2 = 0, enfocados = 0, enfocadosBloque = 0, reloj = performance.now();

  while (s.j < s.total) {
    const j = s.j;
    s.preparar();
    enfocados += s.enfoque;
    if (j % PASOS_OPTICA === 0) enfocadosBloque = 0;
    if (j % PASOS_OPTICA === 0) {
      const k = j / PASOS_OPTICA, e = s.e, { Tf, Tm } = s, ts = Tf[N_CAPTADOR - 1];
      r.Tf.set(Tf, k * N_SISTEMA); r.Tm.set(Tm, k * N_SISTEMA);
      r.optica[k] = s.optica;
      r.entrada[k] = e.entrada; r.salida[k] = ts; r.irradiancia[k] = e.irradiancia;
      r.ambiente[k] = e.ambiente; r.caudal[k] = e.caudal; r.factor[k] = s.optica.factor;
      r.medida[k] = interpolar(medidas.salida, j, s.porMedida);
      // Balance del captador [kW]
      let perd = 0;
      for (let i = 0; i < N_CAPTADOR; i++) perd += perdidasCaptador(Tm[i], e.ambiente) * p.G * (Tm[i] - e.ambiente);
      const tMedia = (ts + e.entrada) / 2;
      r.solar[k] = e.irradiancia * GEOMETRIA.areaTotal / 1000;
      r.perdidas[k] = perd / 1000;
      r.util[k] = e.caudal / 3600 * densidad(tMedia) * calorEspecifico(tMedia) * (ts - e.entrada) / 1000;
    }
    const pot = s.potencia;
    s.integrar();
    const k = Math.floor(j / PASOS_OPTICA), enBloque = Math.min(PASOS_OPTICA, s.total - k * PASOS_OPTICA);
    enfocadosBloque += s.enfoque;
    r.enfoque[k] = enfocadosBloque / enBloque;                  // fracción del intervalo enfocada
    r.absorbida[k] += pot * GEOMETRIA.longitud / 1000 / enBloque;
    error2 += (s.Tf[N_CAPTADOR - 1] - interpolar(medidas.salida, j, s.porMedida)) ** 2;
    if ((j & 255) === 0 && performance.now() - reloj > msBloque) {
      progreso?.(j / s.total);
      await new Promise(ok => setTimeout(ok));
      if (cancelado?.()) return null;
      reloj = performance.now();
    }
  }
  r.rmse = Math.sqrt(error2 / s.total);
  r.fraccionEnfocada = enfocados / s.total;
  return r;
}
