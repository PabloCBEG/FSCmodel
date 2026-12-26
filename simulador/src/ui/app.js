import csv from '../datos/datosMedidos.js';
import { crearParametros, GEOMETRIA, N_SISTEMA, N_CAPTADOR, FIN_METAL, FIN_PERDIDAS } from '../modelo/parametros.js';
import { leerMedidas, simularDia } from '../modelo/simulacion.js';
import { Escena } from './escena.js';
import { Grafica } from './graficas.js';
import { degradadoCSS } from './color.js';

const $ = id => document.getElementById(id);
const num = (v, d = 1) => v.toFixed(d).replace('.', ',').replace(/^-(?=0(,0+)?$)/, '');
const grados = r => r * 180 / Math.PI;
const SIM = '#257de0', MED = '#f47230', ENT = '#00a383', BASE = '#8d999f';
const HORA = 360;                                  // fotogramas por hora (uno cada 10 s)

const medidas = leerMedidas(csv);
let dia = null, original = null, k = 1.5 * HORA, andando = !matchMedia('(prefers-reduced-motion: reduce)').matches;
let rangoDia = [0, 1], tanda = 0, ultimo = 0;

let escena;
try { escena = new Escena($('escena')); }
catch (e) { $('carga').textContent = 'Este navegador no puede abrir la vista 3D (hace falta WebGL).'; throw e; }

const reloj = (f, seg) => {
  const s = Math.round(dia.horaInicio * 3600 + f * dia.segundosFotograma), p = v => String(v).padStart(2, '0');
  return `${p(Math.floor(s / 3600) % 24)}:${p(Math.floor(s / 60) % 60)}${seg ? ':' + p(s % 60) : ''}`;
};
const estrecha = () => $('grafDia').clientWidth < 560;
const grafDia = new Grafica($('grafDia'), {
  formatoX: reloj, alPulsar: x => irA(x),
  marcasX: () => Array.from({ length: 8 }, (_, i) => i * HORA).filter((x, i) => x < dia.n && !(estrecha() && i % 2)),
});
const grafLazo = new Grafica($('grafLazo'), {
  formatoX: (n, largo) => largo ? `${n} m · ${tramo(n)}` : `${n} m`,
  marcasX: () => [0, N_CAPTADOR, FIN_METAL, N_SISTEMA - 1],
  alMover: n => { nodoMarcado = n === null ? -1 : Math.round(n); rotular(); },
});
let nodoMarcado = -1;
const tramo = n => n < N_CAPTADOR ? 'captador' : n < FIN_PERDIDAS ? 'tubería al aire' : 'resto del circuito';

// ---------------------------------------------------------------- simulación

function leerAjustes() {
  const [anyo, mes, d] = ($('aFecha').value || '2009-06-29').split('-').map(Number), limpieza = +$('aLimpieza').value;
  return { anyo, mes, dia: d, factorIrradiancia: +$('aIrr').value, factorCaudal: +$('aCaudal').value,
    deltaEntrada: +$('aEntrada').value, ensuciamiento1: limpieza, ensuciamiento2: limpieza, corregirGamma: $('aGamma').checked };
}
const POR_DEFECTO = JSON.stringify(leerAjustesIniciales());
function leerAjustesIniciales() { $('ajustes').reset(); return leerAjustes(); }

async function simular() {
  const yo = ++tanda, ajustes = leerAjustes();
  escribirAjustes();
  const r = await simularDia(medidas, crearParametros(ajustes), {
    cancelado: () => yo !== tanda,
    progreso: f => { if (yo === tanda) $('carga').textContent = `Simulando el día… ${Math.round(f * 100)} %`; },
  });
  if (!r || yo !== tanda) return;
  $('carga').textContent = '';
  r.esOriginal = JSON.stringify(ajustes) === POR_DEFECTO;
  dia = r;
  if (r.esOriginal) original = r;
  let a = Infinity, b = -Infinity;
  for (const v of r.Tf) { if (v < a) a = v; if (v > b) b = v; }
  rangoDia = [a, b];
  escena.fijarDia(r.ang, r.p);
  $('subtitulo').textContent = `Medidas del 29/06/2009${ajustes.mes === 6 && ajustes.dia === 29 ? '' : ` con el sol del ${ajustes.dia}/${ajustes.mes}`}`;
  resumir(); curvaDia(); irA(k);
}

function escribirAjustes() {
  const texto = { aIrr: v => `${Math.round(v * 100)} %`, aCaudal: v => `${Math.round(v * 100)} %`,
    aEntrada: v => `${v > 0 ? '+' : ''}${v} ºC`, aLimpieza: v => `${Math.round(v * 100)} %` };
  for (const id in texto) document.querySelector(`label[for=${id}] output`).textContent = texto[id](+$(id).value);
}

function resumir() {
  const media = v => v.reduce((a, b) => a + b, 0) / v.length;
  let t = `Error frente a la salida medida: ${num(dia.rmse, 2)} ºC (RMSE).`;
  if (!dia.esOriginal && original) {
    const d = media(dia.salida) - media(original.salida), q = media(dia.util) - media(original.util);
    t = `Frente al modelo original: salida media ${d >= 0 ? '+' : ''}${num(d)} ºC y potencia útil media ${q >= 0 ? '+' : ''}${num(q)} kW. ${t}`;
  }
  if (dia.fraccionEnfocada < 1) t += ` Desenfocado el ${num((1 - dia.fraccionEnfocada) * 100)} % del día por superar 180 ºC a la salida.`;
  $('resultado').textContent = t;
}

// ---------------------------------------------------------------- gráficas

function claves(caja, series) {
  caja.replaceChildren(...series.map(s => {
    const e = document.createElement('span'), i = document.createElement('i');
    i.style.background = s.color; e.append(i, s.nombre); return e;
  }));
}

function curvaDia() {
  const v = $('selCurva').value, d = dia, comparar = !d.esOriginal && original;
  const previa = (c, nombre = 'Modelo original') => comparar ? [{ nombre, color: BASE, y: original[c], discontinua: true, ancho: 1.5 }] : [];
  const [series, unidad, decimales, minimo] = {
    temperaturas: [[{ nombre: 'Salida medida', color: MED, y: d.medida, ancho: 3.5 }, ...previa('salida', 'Salida, modelo original'),
      { nombre: 'Salida simulada', color: SIM, y: d.salida }, { nombre: 'Entrada', color: ENT, y: d.entrada }], 'ºC', 1],
    irradiancia: [[...previa('irradiancia'), { nombre: 'Irradiancia', color: SIM, y: d.irradiancia }], 'W/m²', 0, 0],
    factor: [[...previa('factor'), { nombre: 'Factor óptico', color: SIM, y: d.factor }], '', 3, 0],
    caudal: [[...previa('caudal'), { nombre: 'Caudal', color: SIM, y: d.caudal }], 'm³/h', 2, 0],
    potencias: [[{ nombre: 'Absorbida', color: MED, y: d.absorbida }, { nombre: 'Llevada por el fluido', color: SIM, y: d.util },
      { nombre: 'Pérdidas', color: ENT, y: d.perdidas }], 'kW', 1, 0],
  }[v];
  const bandas = [];
  for (let i = 0; i < d.n; i++) if (d.optica[i].solAlNorte) {
    const b = bandas.at(-1); if (b && b.x1 === i) b.x1++; else bandas.push({ x0: i, x1: i + 1, color: '#fbe9ec', texto: 'Sol al norte del eje' });
  }
  claves($('claves'), series);
  grafDia.datos(series, { x1: d.n - 1, unidad, decimales, minimo, bandas });
}

// ---------------------------------------------------------------- instante actual

function irA(f) { if (!dia) return; k = Math.max(0, Math.min(dia.n - 1, f)); pintar(); }

function mostrada() {
  const i = Math.floor(k), i2 = Math.min(dia.n - 1, i + 1), f = k - i;
  const mezcla = M => { const v = new Float32Array(N_SISTEMA);
    for (let n = 0; n < N_SISTEMA; n++) { const a = M[i * N_SISTEMA + n]; v[n] = a + (M[i2 * N_SISTEMA + n] - a) * f; } return v; };
  return { i, Tf: mezcla(dia.Tf), Tm: mezcla(dia.Tm), en: c => dia[c][i] + (dia[c][i2] - dia[c][i]) * f };
}

let vista3d = null;
function pintar() {
  const { i, Tf, Tm, en } = mostrada(), o = dia.optica[i], enfoque = dia.enfoque[i];
  let [min, max] = rangoDia;
  if ($('selEscala').value === 'instante') {
    const T = $('selMagnitud').value === 'Tm' ? Tm.subarray(0, FIN_METAL) : Tf;
    min = Math.min(...T); max = Math.max(...T);
  } else if ($('selMagnitud').value === 'Tm') max += 8;
  vista3d = { optica: o, Tf, Tm, min, max, irradiancia: en('irradiancia'), enfoque };
  escena.actualizar(vista3d);
  $('escMin').textContent = `${num(min)} ºC`; $('escMax').textContent = `${num(max)} ºC`;
  $('nPerdidos').textContent = escena.recuento.perdidos ? `${escena.recuento.perdidos} de ${escena.recuento.perdidos + escena.recuento.reflejados}` : 'ninguno';
  $('avisoRayos').hidden = escena.rayos === 'ninguno';

  $('hora').textContent = reloj(k);
  $('solar').textContent = `hora oficial · ${Math.floor(o.ts)}:${String(Math.floor(o.ts % 1 * 60)).padStart(2, '0')} solar`;
  const estado = $('enfoque');
  estado.textContent = enfoque === 1 ? 'Enfocado' : enfoque === 0 ? 'Desenfocado' : `Enfocado el ${Math.round(enfoque * 100)} %`;
  estado.classList.toggle('fuera', enfoque < 1);
  const g = $('avisoGamma');
  g.hidden = !o.solAlNorte;
  if (o.solAlNorte) g.textContent = dia.p.corregirGamma
    ? 'El sol está al norte del eje del captador. Con la corrección activada, todas las filas apuntan al receptor.'
    : 'El sol está al norte del eje del captador. En este tramo el modelo original orienta mal las filas 1 a 6 y calcula un factor óptico demasiado bajo.';

  $('cSalida').textContent = `${num(en('salida'))} ºC`; $('cMedida').textContent = `${num(en('medida'))} ºC`;
  $('cEntrada').textContent = `${num(en('entrada'))} ºC`; $('cCaudal').textContent = `${num(en('caudal'), 2)} m³/h`;
  $('cIrr').textContent = `${num(en('irradiancia'), 0)} W/m²`; $('cFactor').textContent = num(o.factor, 3);
  $('cAmb').textContent = `${num(en('ambiente'))} ºC`; $('cAltura').textContent = `${num(grados(o.altura))}º`;

  const solar = Math.max(1, en('solar'));
  $('balance').innerHTML = [['Sol sobre los espejos', 'solar'], ['Absorbida por el tubo', 'absorbida'],
    ['Pérdidas al ambiente', 'perdidas'], ['Llevada por el fluido', 'util']]
    .map(([t, c]) => `<span>${t}</span><i style="width:${Math.max(0, Math.min(100, en(c) / solar * 100))}%"></i><b>${num(en(c))} kW</b>`).join('');

  const series = [{ nombre: 'Fluido', color: SIM, y: Tf }, { nombre: 'Metal', color: MED, y: Tm, hasta: FIN_METAL }];
  grafLazo.datos(series, { x1: N_SISTEMA - 1, unidad: 'ºC', bandas: [{ x0: 0, x1: N_CAPTADOR, color: '#fdf1d3', texto: 'Captador', abajo: true }] });
  if (!$('clavesLazo').childElementCount) claves($('clavesLazo'), series);
  grafDia.cursor = k; grafDia.dibujar();
  const s = $('grafDia');
  s.setAttribute('aria-valuemin', 0); s.setAttribute('aria-valuemax', dia.n - 1); s.setAttribute('aria-valuenow', Math.round(k)); s.setAttribute('aria-valuetext', reloj(k));
  tablaFilas(o); rotular();
}

function tablaFilas(o) {
  const cuerpo = $('filas');
  if (!cuerpo.closest('details').open) return;
  if (!cuerpo.childElementCount) cuerpo.innerHTML = GEOMETRIA.XE.map((x, f) =>
    `<tr data-f="${f}"><td><button type="button">${f + 1}</button></td><td>${num(x)} m</td><td></td><td></td></tr>`).join('');
  [...cuerpo.rows].forEach((tr, f) => {
    tr.cells[2].textContent = `${num(grados(o.inclinacion[f]))}º`;
    tr.cells[3].textContent = `${num(Math.abs(o.sombra[f]) * 100, 0)} cm`;
    tr.classList.toggle('on', f === escena.filaElegida);
  });
}

// Rótulos anclados a puntos del lazo
const rotulos = new Map();
function rotular() {
  if (!vista3d) return;
  const T = vista3d.Tf, lista = [['Entrada', 0], ['Salida del captador', N_CAPTADOR - 1], ['Fin del lazo', N_SISTEMA - 1]];
  if (nodoMarcado >= 0) lista.push([`${nodoMarcado} m`, nodoMarcado, 'marca']);
  const vistos = new Set();
  for (const [t, n, clave = t] of lista) {
    const p = escena.proyectarNodo(n);
    if (!p) continue;
    vistos.add(clave);
    let e = rotulos.get(clave);
    if (!e) { e = Object.assign(document.createElement('span'), { className: 'rotulo' }); rotulos.set(clave, e); $('rotulos').append(e); }
    e.hidden = false; e.textContent = `${t} · ${num(T[n])} ºC`;
    const medio = e.offsetWidth / 2 + 4, x = Math.max(medio, Math.min($('escena').clientWidth - medio, p[0]));
    e.style.transform = `translate(${x.toFixed(1)}px, ${p[1].toFixed(1)}px) translate(-50%, -100%)`;
  }
  for (const [c, e] of rotulos) if (!vistos.has(c)) e.hidden = true;
}

// ---------------------------------------------------------------- mandos

const elegirFila = f => { escena.filaElegida = escena.filaElegida === f ? -1 : f; if (dia) pintar(); };
const reproducir = v => { andando = v; $('btnPlay').textContent = v ? 'Pausa' : 'Reproducir'; };
reproducir(andando);
$('degradado').style.background = degradadoCSS;
$('btnPlay').onclick = () => { if (!andando && dia && k >= dia.n - 1) k = 0; reproducir(!andando); };
$('selCurva').onchange = () => dia && curvaDia();
$('selRayos').onchange = e => { escena.rayos = e.target.value; if (dia) pintar(); };
$('selMagnitud').onchange = e => { escena.magnitud = e.target.value; if (dia) pintar(); };
$('selEscala').onchange = () => dia && pintar();
document.querySelector('.vistas').onclick = e => {
  const b = e.target.closest('button'); if (!b) return;
  document.querySelectorAll('.vistas button').forEach(x => x.classList.toggle('on', x === b));
  escena.irA(b.dataset.vista);
};
let espera;
const cambio = () => { escribirAjustes(); clearTimeout(espera); espera = setTimeout(simular, 120); };
$('ajustes').addEventListener('input', cambio);
$('ajustes').addEventListener('reset', () => setTimeout(cambio));
$('ajustes').addEventListener('submit', e => e.preventDefault());
document.querySelector('details').addEventListener('toggle', () => dia && pintar());
$('filas').onclick = e => { const tr = e.target.closest('tr'); if (tr) elegirFila(+tr.dataset.f); };
$('grafDia').addEventListener('keydown', e => {
  const d = { ArrowRight: 6, ArrowLeft: -6, PageUp: 90, PageDown: -90, Home: -1e9, End: 1e9 }[e.key];
  if (d) { e.preventDefault(); irA(k + d); }
});
addEventListener('keydown', e => { if (e.key === ' ' && (e.target === document.body || e.target === $('grafDia'))) { e.preventDefault(); $('btnPlay').click(); } });

// Puntero sobre la escena: ficha del espejo o del trozo de tubo; un clic elige la fila
const lona = escena.renderer.domElement, ficha = $('ficha');
let pulsado = null;
lona.addEventListener('pointerdown', e => { pulsado = [e.clientX, e.clientY]; ficha.hidden = true; });
lona.addEventListener('pointerup', e => {
  if (!pulsado || Math.hypot(e.clientX - pulsado[0], e.clientY - pulsado[1]) > 5) return;
  const q = escena.señalar(e.clientX, e.clientY);
  if (q?.fila !== undefined) elegirFila(q.fila); else if (!q && escena.filaElegida >= 0) elegirFila(escena.filaElegida);
});
lona.addEventListener('pointerleave', () => { ficha.hidden = true; });
lona.addEventListener('pointermove', e => {
  if (e.buttons || !vista3d) return;
  const q = escena.señalar(e.clientX, e.clientY);
  ficha.hidden = !q; lona.style.cursor = q?.fila !== undefined ? 'pointer' : '';
  if (!q) return;
  const lineas = q.fila !== undefined
    ? [`Fila ${q.fila + 1}`, `Inclinación ${num(grados(vista3d.optica.inclinacion[q.fila]))}º`, 'Pulsa para ver solo sus rayos']
    : [`${q.nodo} m · ${tramo(q.nodo)}`, `Fluido ${num(vista3d.Tf[q.nodo])} ºC`, q.nodo < FIN_METAL ? `Metal ${num(vista3d.Tm[q.nodo])} ºC` : 'Metal no calculado aquí'];
  ficha.replaceChildren(...lineas.map((t, i) => Object.assign(document.createElement(i ? 'span' : 'b'), { textContent: t })));
  const r = lona.getBoundingClientRect(), x = e.clientX - r.left, y = e.clientY - r.top;
  ficha.style.left = `${Math.min(x + 14, r.width - ficha.offsetWidth - 8)}px`; ficha.style.top = `${Math.min(y + 14, r.height - ficha.offsetHeight - 8)}px`;
});

function bucle(t) {
  const dt = Math.min(0.1, (t - ultimo) / 1000 || 0); ultimo = t;
  if (dia) {
    const v = +$('selVelocidad').value;
    if (andando) {
      irA(k + dt * v / dia.segundosFotograma);
      if (k >= dia.n - 1) reproducir(false);
      // El fluido va a ~1 m/s; al acelerar la simulación los anillos se limitan a 6x para poder seguirlos
      const q = dia.caudal[Math.floor(k)], real = (q < 0.5 ? 0.35 : q) / 3600 / dia.p.Af;
      escena.avanzarFluido(real * Math.min(v, 6) * dt, dia.p);
    } else if (!escena.avance) escena.avanzarFluido(1, dia.p);
  }
  escena.dibujar(dt);
  rotular();
  if (!visor.parado) requestAnimationFrame(bucle);
}
// Acceso desde la consola del navegador y desde las pruebas
const visor = window.visor = { escena, irA, reproducir, bucle, parado: false, get dia() { return dia; }, get k() { return k; } };

simular();
requestAnimationFrame(bucle);
