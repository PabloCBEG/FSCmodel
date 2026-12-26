// Gráficas de líneas en canvas 2D: ejes discretos, cursor y lectura al pasar el puntero.
const TINTA = '#1a2830', SUAVE = '#5d6d76', REJA = '#e3e8ea';

function pasoBonito(rango, n) {
  const b = rango / n, e = 10 ** Math.floor(Math.log10(b));
  return [1, 2, 5, 10].find(k => k * e >= b) * e;
}

export class Grafica {
  /** opciones: { formatoX, marcasX, unidad, alMover(x), alPulsar(x) } */
  constructor(caja, opciones) {
    this.caja = caja; this.o = opciones; this.series = []; this.bandas = []; this.cursor = null; this.raton = null;
    this.lienzo = caja.appendChild(document.createElement('canvas'));
    this.globo = caja.appendChild(Object.assign(document.createElement('div'), { className: 'globo', hidden: true }));
    let arrastrando = false;
    const x = ev => this.aDato(ev.clientX - this.lienzo.getBoundingClientRect().left);
    this.lienzo.addEventListener('pointerdown', ev => {
      if (!opciones.alPulsar) return;
      arrastrando = true; this.lienzo.setPointerCapture(ev.pointerId); opciones.alPulsar(x(ev));
    });
    this.lienzo.addEventListener('pointermove', ev => {
      this.raton = x(ev); if (arrastrando) opciones.alPulsar(this.raton);
      opciones.alMover?.(this.raton); this.dibujar();
    });
    this.lienzo.addEventListener('pointerup', () => { arrastrando = false; });
    this.lienzo.addEventListener('pointercancel', () => { arrastrando = false; });
    this.lienzo.addEventListener('pointerleave', () => { this.raton = null; opciones.alMover?.(null); this.dibujar(); });
    new ResizeObserver(() => this.dibujar()).observe(caja);
  }

  /** series: [{ nombre, color, y: ArrayLike, ancho, discontinua, hasta }] con x = índice de la muestra. */
  datos(series, { x0 = 0, x1, unidad, bandas = [], minimo, decimales = 1 }) {
    Object.assign(this, { series, x0, x1, bandas, unidad, decimales });
    let a = Infinity, b = -Infinity;
    for (const s of series) for (let i = 0; i < (s.hasta ?? s.y.length); i++) { const v = s.y[i]; if (v < a) a = v; if (v > b) b = v; }
    if (minimo !== undefined) a = Math.min(a, minimo);
    if (b - a < 1e-6) b = a + 1;
    const p = this.paso = pasoBonito(b - a, 3);
    this.y0 = Math.floor(a / p + 1e-9) * p; this.y1 = Math.ceil(b / p - 1e-9) * p;
    this.dibujar();
  }

  get marco() { return { i: 40, d: this.w - 12, a: 10, b: this.h - 22 }; }
  aX(x) { const m = this.marco; return m.i + (x - this.x0) / (this.x1 - this.x0) * (m.d - m.i); }
  aY(y) { const m = this.marco; return m.b - (y - this.y0) / (this.y1 - this.y0) * (m.b - m.a); }
  aDato(px) { const m = this.marco; return Math.max(this.x0, Math.min(this.x1, this.x0 + (px - m.i) / (m.d - m.i) * (this.x1 - this.x0))); }

  dibujar() {
    this.w = this.caja.clientWidth; this.h = this.caja.clientHeight;
    if (!this.w || !this.h || !this.series.length) return;
    const e = Math.min(devicePixelRatio, 2), c = this.lienzo, g = c.getContext('2d'), m = this.marco;
    const W = Math.round(this.w * e), H = Math.round(this.h * e);
    if (c.width !== W || c.height !== H) { c.width = W; c.height = H; }
    g.setTransform(e, 0, 0, e, 0, 0); g.clearRect(0, 0, this.w, this.h);
    g.font = '12px system-ui, sans-serif'; g.lineJoin = 'round';

    for (const b of this.bandas) {
      const x = this.aX(b.x0), w = this.aX(b.x1) - x;
      g.fillStyle = b.color; g.fillRect(x, m.a, w, m.b - m.a);
      if (b.texto && g.measureText(b.texto).width < w - 8) { g.fillStyle = SUAVE; g.textAlign = 'left'; g.textBaseline = b.abajo ? 'bottom' : 'top'; g.fillText(b.texto, x + 5, b.abajo ? m.b - 3 : m.a + 3); }
    }
    g.strokeStyle = REJA; g.lineWidth = 1; g.fillStyle = SUAVE; g.textAlign = 'right'; g.textBaseline = 'middle';
    for (let y = this.y0; y <= this.y1 + this.paso / 1e3; y += this.paso) {
      const py = Math.round(this.aY(y)) + 0.5;
      g.beginPath(); g.moveTo(m.i, py); g.lineTo(m.d, py); g.stroke();
      g.fillText(this.paso < 1 ? y.toFixed(1).replace('.', ',') : Math.round(y), m.i - 6, py);
    }
    g.textBaseline = 'top';
    for (const x of this.o.marcasX()) {
      const t = this.o.formatoX(x), px = this.aX(x), w = g.measureText(t).width / 2;
      g.textAlign = 'center'; g.fillText(t, Math.max(m.i + w - 8, Math.min(m.d - w + 8, px)), m.b + 6);
    }
    for (const s of this.series) {
      g.strokeStyle = s.color; g.lineWidth = s.ancho ?? 2; g.setLineDash(s.discontinua ? [4, 3] : []);
      g.beginPath();
      const n = s.hasta ?? s.y.length, salto = Math.max(1, Math.floor(n / (this.w * 1.5)));
      for (let i = 0; i < n; i += salto) g.lineTo(this.aX(i), this.aY(s.y[i]));
      g.stroke();
    }
    g.setLineDash([]);
    if (this.cursor !== null) {
      const px = this.aX(this.cursor);
      g.strokeStyle = TINTA; g.lineWidth = 1.5; g.beginPath(); g.moveTo(px, m.a - 4); g.lineTo(px, m.b); g.stroke();
      g.fillStyle = TINTA; g.beginPath(); g.arc(px, m.a - 4, 4.5, 0, 7); g.fill();
    }
    this.lectura(g);
  }

  lectura(g) {
    if (this.raton === null) { this.globo.hidden = true; return; }
    const i = Math.round(this.raton), px = this.aX(i), m = this.marco;
    g.strokeStyle = SUAVE; g.lineWidth = 1; g.beginPath(); g.moveTo(px, m.a); g.lineTo(px, m.b); g.stroke();
    this.globo.replaceChildren(Object.assign(document.createElement('b'), { textContent: this.o.formatoX(i, true) }));
    for (const s of this.series) {
      if (i >= (s.hasta ?? s.y.length)) continue;
      const fila = document.createElement('span'), marca = document.createElement('i');
      marca.style.background = s.color;
      fila.append(marca, `${s.nombre} ${s.y[i].toFixed(this.decimales).replace('.', ',')} ${this.unidad}`);
      this.globo.append(fila);
    }
    this.globo.hidden = false;
    const ancho = this.globo.offsetWidth;
    this.globo.style.left = `${px + ancho + 16 > this.w ? px - ancho - 10 : px + 10}px`;
  }
}
