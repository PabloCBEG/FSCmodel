// Parámetros de la planta: los mismos de Fresnel.Inicializacion() (Fresnel.cs).
const f = Math.fround;   // En C# las propiedades ópticas son float: se conserva el redondeo.

export const N_SISTEMA = 254;        // trozos de 1 m en que se divide el lazo
export const N_CAPTADOR = 64;        // [0, 64)    tubo absorbedor, recibe radiación
export const FIN_METAL = 135;        // [64, 135)  tubería al aire: el metal también se integra
export const FIN_PERDIDAS = 165;     // [135, 165) tubería al aire con el metal fijo; [165, 254) resto
export const PASOS_OPTICA = 40;      // la óptica se recalcula cada 40 pasos (10 s)

export const GEOMETRIA = Object.freeze({
  XE: Object.freeze([-3.5, -2.8, -2.1, -1.4, -0.7, 0, 0.7, 1.4, 2.1, 2.8, 3.5]), // eje de cada fila [m]
  semiancho: 0.25,        // "Anchuraespejos": media anchura del espejo [m]
  alturaTubo: 4,          // del plano de espejos al tubo [m]
  longitud: 64,           // [m]
  areaTotal: 352,         // [m2]
  espejosPorFila: 16,     // de la escena de Unity (SolarMovementSupport.cs)
});

export function crearParametros(cambios = {}) {
  const absortancia = f(0.94), transmisividad = f(0.96), reflectividad = f(f(0.9) * f(0.9));
  const reflectividadSecundaria = f(0.77);
  const p = {
    anyo: 2009, mes: 6, dia: 29,
    tint: 0.25,                         // paso de integración [s]
    segundosMedida: 60,
    longitud: -6, latitud: 37.41,
    orientacion: (12 + 3 / 600 + 11 / 3600) * Math.PI / 180,
    di: 0.068, de: 0.071,               // tubo absorbedor [m]
    di2: 0.076986659489532, de2: 0.16,  // tubería exterior [m]
    G: 5.5,                             // apertura [m]
    pm: 8027, Cm: 500,                  // acero 1.4404
    ensuciamiento1: 0.8, ensuciamiento2: 0.8,
    tMaxSalida: 180,                    // por encima se desenfoca (Simulacion.cs)
    // Modificadores del visualizador. Con estos valores se reproduce la simulación de Unity.
    factorIrradiancia: 1, factorCaudal: 1, deltaEntrada: 0,
    opticaLegacy: false,                // óptica original de MATLAB; ver docs/MODELO.md, "Sol al norte del eje"
    ...cambios,
  };
  const area = d => Math.PI * d * d / 4;
  p.L = Math.PI * p.di;   p.Af = area(p.di);    p.Am = area(p.de) - area(p.di);
  p.L2 = Math.PI * p.di2; p.Af2 = area(p.di2);  p.Am2 = area(p.de2) - area(p.di2);
  p.eficiencia = [absortancia, reflectividad, transmisividad, reflectividadSecundaria,
    f(p.ensuciamiento1), f(p.ensuciamiento2)].reduce((a, b) => f(a * b));
  return p;
}
