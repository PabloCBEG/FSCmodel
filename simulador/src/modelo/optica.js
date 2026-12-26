// Modelo solar y óptico. Traslada FresnelSupport.cs (CalculoHoraSolar ... CalculoParteSombreada).
//
// Ejes del modelo: x transversal (horizontal, 12º al oeste del sur), y vertical, z a lo largo del tubo
// (hacia el este). El azimut se mide desde el sur y es positivo hacia el este (mañana).
import { GEOMETRIA } from './parametros.js';

const { cos, sin, acos, asin, atan, sqrt, abs, max, min, PI } = Math;
const RAD = PI / 180;

export function diaJuliano(anyo, mes, dia) {
  const dias = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31];
  if (anyo % 4 === 0 && (anyo % 100 > 0 || anyo % 400 === 0)) dias[1] = 29;
  let suma = dia;
  for (let i = 0; i < mes - 1; i++) suma += dias[i];
  return suma;
}

export const anguloDiario = (anyo, mes, dia) => (2 * PI / 365) * (diaJuliano(anyo, mes, dia) - 1);

/** Hora solar [h] a partir de la hora oficial. */
export function horaSolar(hora, minuto, mes, ang, longitud) {
  const verano = mes < 4 || mes > 10 ? 60 : 120;
  const Et = (0.000075 + 0.001868 * cos(ang) - 0.032077 * sin(ang)
    - 0.014615 * cos(2 * ang) - 0.04089 * sin(2 * ang)) * 229.18;
  return hora + minuto / 60 - (verano + abs(longitud * 4) - Et) / 60;
}

/** Altura y azimut del sol [rad]. */
export function posicionSol(ts, ang, latitudGrados) {
  const decl = 0.006918 - 0.399912 * cos(ang) + 0.070257 * sin(ang) - 0.006758 * cos(2 * ang)
    + 0.000907 * sin(2 * ang) - 0.002697 * cos(3 * ang) + 0.00148 * sin(3 * ang);
  const lat = latitudGrados * PI / 180, h = (ts - 12) * 15 * RAD;
  const altura = asin(sin(decl) * sin(lat) + cos(decl) * cos(lat) * cos(h));
  let azimut = acos(max(-1, min(1, (sin(altura) * sin(lat) - sin(decl)) / (cos(altura) * cos(lat)))));
  if (cos(decl) * sin(h) / cos(altura) > 0) azimut = -azimut;
  return { altura, azimut };
}

/**
 * Estado óptico completo para una hora solar. `factor` es el Factorsombra del modelo; el resto son
 * los valores intermedios que el visualizador dibuja.
 */
export function calcularOptica(ts, ang, p) {
  const { XE, semiancho: A, alturaTubo: Y, longitud: LP, areaTotal } = GEOMETRIA;
  const nf = XE.length;
  const { altura, azimut } = posicionSol(ts, ang, p.latitud);
  const ori = p.orientacion;

  // Vector al sol con su signo real. El modelo original usa |z|, que basta para sus cálculos.
  const sol = [cos(altura) * cos(azimut + ori), sin(altura), cos(altura) * sin(azimut + ori)];
  const mod2d = sqrt(sol[0] ** 2 + sol[1] ** 2);
  // Las fórmulas solo valen con el sol al sur del eje (x >= 0). Al norte se resuelve el caso simétrico,
  // con el sol reflejado al otro lado, y al final se invierten las filas. La óptica legacy no lo hace.
  const solAlNorte = altura > 0 && sol[0] < 0;
  const simetrico = sol[0] < 0 && !p.opticaLegacy, solX = simetrico ? -sol[0] : sol[0];
  let gamma = atan(sol[1] / solX);
  if (altura <= 0) gamma = 0;

  // Inclinación de cada fila (0 = horizontal, positiva hacia +x)
  const inclinacion = new Array(nf);
  for (let j = 0; j < nf; j++) {
    const r = sqrt(XE[j] ** 2 + Y ** 2), rx = -XE[j] / r, ry = Y / r;
    const beta = atan(ry / abs(rx));
    const theta = acos(max(-1, min(1, (rx * solX + ry * sol[1]) / mod2d))) / 2;
    if (j < 5) inclinacion[j] = PI / 2 - beta + (gamma >= beta ? -theta : theta);
    else if (j === 5) inclinacion[j] = theta;
    else inclinacion[j] = beta + theta - PI / 2;
  }

  // Anchura de cada fila en sombra de su vecina [m]
  const sombra = new Array(nf).fill(0);
  for (let k = 0; k < nf - 1; k++) {
    const pi = inclinacion[k], pj = inclinacion[k + 1];
    if (!(pi > 0) || pj === 0 || Number.isNaN(pj)) continue;
    const dx = abs(XE[k + 1] + (pj > 0 ? -1 : 1) * A * cos(pj) - (XE[k] + A * cos(pi)));
    const dy = abs(A * sin(pj) + A * sin(pi));
    const w = atan(dy / dx);
    if (gamma < w) sombra[k] = sqrt(dx * dx + dy * dy) * sin(w - gamma) / sin(pi + gamma);
  }
  let areaSombra = 0;
  for (let j = 0; j < nf; j++) areaSombra += abs(sombra[j]) * 32;
  const sinSombra = 1 - areaSombra / areaTotal;

  // Coseno del ángulo de incidencia por fila; el modelo se queda con el máximo.
  const cosenos = inclinacion.map(i =>
    i === 0 ? abs(cos(1)) : abs(cos(PI / 2 - gamma - abs(i))));
  const coseno = max(...cosenos);

  // Extremo del tubo al que no llega luz porque los rayos entran oblicuos
  const tan = sqrt(sol[2] ** 2 / (1 - sol[2] ** 2));
  let desplazamiento = 0;
  for (let j = 0; j < nf; j++) desplazamiento += sqrt(XE[j] ** 2 + Y ** 2) * tan / nf;
  const tuboIluminado = max(0, min(1, 1 - desplazamiento / LP));

  let factor = tuboIluminado * coseno * sinSombra;
  if (factor < 0 || altura < 0) factor = 0;
  if (factor > 1) factor = 1;
  if (simetrico) {
    inclinacion.reverse().forEach((v, j) => { inclinacion[j] = -v; });
    sombra.reverse(); cosenos.reverse();
  }
  return { ts, altura, azimut, sol, gamma, solAlNorte, inclinacion, sombra, sinSombra, cosenos, coseno,
    desplazamiento, tuboIluminado, factor };
}
