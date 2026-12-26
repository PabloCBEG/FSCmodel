// Modelo térmico: traslada CalculoTemperaturaEnSitio, CalculoCaracteristicasDelFluido y
// CalculoPerdidasMetal (FresnelSupport.cs). Un paso explícito de p.tint segundos.
import { N_CAPTADOR, FIN_METAL, FIN_PERDIDAS, N_SISTEMA } from './parametros.js';

const SUP = 64 * 11 * 0.5;   // superficie de espejo de referencia [m2]
const previo = new Float64Array(N_SISTEMA);

export const densidad = t => (-0.002549807548 * t - 0.202618731192) * t + 1003.917572929273;
export const calorEspecifico = t => (((0.000000516739 * t - 0.000156862606) * t + 0.027679455287) * t
  - 1.626420964922) * t + 4207.403959277281;
const hv = t => (((0.000000001338864e5 * t - 0.000000778905228e5) * t + 0.000187251179615e5) * t
  - 0.025731157369768e5) * t + 4.108383857418933e5;

/** Coeficiente de pérdidas del captador, por m2 de espejo [W/(m2 ºC)]. */
export const perdidasCaptador = (tm, ta) => (0.45659247191149893 / SUP) * (tm - ta) - 1.062045206593238 / SUP;

/** Avanza un paso; actualiza Tm y Tf en el sitio. `potencia` = radiación absorbida [W/m de tubo]. */
export function pasoTermico(Tm, Tf, ta, potencia, caudal, p) {
  const { Af, Af2, Am, Am2, G, L, L2, tint } = p;
  // Ajuste heredado: por debajo de 0.5 m3/h, propiedades con 10 veces el caudal y transporte a 0.35.
  let caudalPropiedades = caudal;
  if (caudal < 0.5) { caudalPropiedades = caudal * 10; caudal = 0.35; }
  const fc = Math.pow(caudalPropiedades / 3600, 0.8), q = caudal / 3600;
  const kM = tint / (p.pm * p.Cm * Am), kM2 = tint / (p.pm * p.Cm * Am2);

  for (let n = 0; n < N_SISTEMA; n++) {
    const tm = Tm[n], tf = Tf[n];
    const rhoCp = densidad(tf) * calorEspecifico(tf);
    if (n < N_CAPTADOR) {
      const ht = hv(tf) * fc;
      previo[n] = tf + ((L * ht * tint) / (Af * rhoCp)) * (tm - tf);
      Tm[n] = tm + kM * (potencia - perdidasCaptador(tm, ta) * G * (tm - ta) - L * ht * (tm - tf));
    } else {
      const hl = n < FIN_PERDIDAS ? 0.0140251565842975 * (tf - ta) * 0.09 + 7.328725247698581 * 0.09 : 0.290223 * 5;
      previo[n] = tf - L2 * hl * (tf - ta) * tint / (Af2 * rhoCp);
      if (n < FIN_METAL) {
        const ht = hv(tf) * fc;
        Tm[n] = tm + kM2 * (0 - hl * Math.PI * 0.16 * (tm - ta) * 0.1 - L2 * 0.01 * ht * (tm - tf));
      }
    }
  }
  // Transporte con el caudal (upwind, trozos de 1 m)
  Tf[0] = previo[0];
  const c1 = q * tint / Af;
  for (let n = 1; n < N_CAPTADOR; n++) Tf[n] = previo[n] - c1 * (previo[n] - previo[n - 1]);
  for (let n = N_CAPTADOR; n < N_SISTEMA; n++) {
    const incx = n - 1 < N_CAPTADOR ? 1 : 0.9;
    Tf[n] = previo[n] - q * tint / (Af2 * incx) * (previo[n] - previo[n - 1]);
  }
}
