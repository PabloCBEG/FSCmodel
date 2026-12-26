// Escena 3D del captador. Solo dibuja: todos los ángulos y temperaturas vienen del modelo.
//
// El modelo usa x = transversal (sur), y = arriba, z = a lo largo del tubo (este), que es un triedro a
// izquierdas. Three.js es a derechas, así que aquí z_escena = 32 - z_modelo (el oeste queda en +z).
import * as THREE from 'three';
import { OrbitControls } from '../../vendor/OrbitControls.js';
import { GEOMETRIA, N_SISTEMA, N_CAPTADOR, FIN_METAL } from '../modelo/parametros.js';
import { posicionSol } from '../modelo/optica.js';
import { colorTemperatura } from './color.js';

const { XE, semiancho, alturaTubo, longitud, espejosPorFila } = GEOMETRIA;
const BASE = 1.1;                       // altura del plano de espejos sobre el suelo [m]
const ALTO = BASE + alturaTubo;
const MEDIO = longitud / 2;
const R_TUBO = 0.11, R_TUBERIA = 0.16;  // radios dibujados (ampliados; los reales son 0.036 y 0.08 m)
const RADIO_CIELO = 32;                 // el recorrido del sol se dibuja cerca para que quepa en la vista
const GRIS_SIN_CALCULO = [150, 158, 163];
const ACERTAR = 0.3;                    // semiabertura del receptor para dar un rayo por captado [m]

// Trazado ilustrativo de los 190 m de tubería que el modelo coloca tras el captador.
const TRAZADO = [[0, ALTO, -32], [0, ALTO, -33.5], [0, 0.6, -33.5], [-6.5, 0.6, -33.5], [-6.5, 0.6, 30],
  [-8.5, 0.6, 30], [-8.5, 0.6, 0], [-10.5, 0.6, 0], [-10.5, 0.6, 30], [-12.5, 0.6, 30], [-12.5, 0.6, 0],
  [-14.5, 0.6, 0], [-14.5, 0.6, 30]];

export const VISTAS = {
  general: { pos: [46, 25, 60], mira: [-4, 7, 4.5] },
  transversal: { pos: [0.6, 3.6, 43.5], mira: [0, 3.1, 20] },
  receptor: { pos: [5.2, 3.2, 38], mira: [0, 4.4, 24] },
  planta: { pos: [-3.99, 78, 0], mira: [-4, 0, 0] },
  tuberia: { pos: [-33, 17, 40], mira: [-7, 0, 6] },
};

/** Curva que recorre una poligonal con las esquinas redondeadas, parametrizada por longitud. */
class CurvaTuberia extends THREE.Curve {
  constructor(puntos, largo, radio = 0.45) {
    super();
    const camino = new THREE.CurvePath(), v = puntos.map(p => new THREE.Vector3(...p));
    let previo = v[0];
    for (let i = 1; i < v.length - 1; i++) {
      const a = v[i].clone().add(v[i - 1].clone().sub(v[i]).setLength(radio));
      const b = v[i].clone().add(v[i + 1].clone().sub(v[i]).setLength(radio));
      camino.add(new THREE.LineCurve3(previo, a));
      camino.add(new THREE.QuadraticBezierCurve3(a, v[i], b));
      previo = b;
    }
    camino.add(new THREE.LineCurve3(previo, v[v.length - 1]));
    this.camino = camino;
    this.fraccion = Math.min(1, largo / camino.getLength());
  }
  getPoint(t, destino = new THREE.Vector3()) { return destino.copy(this.camino.getPointAt(t * this.fraccion)); }
  getPointAt(t, destino) { return this.getPoint(t, destino); }
  getTangentAt(t, destino) { return this.getTangent(t, destino); }
}

export class Escena {
  constructor(contenedor) {
    this.contenedor = contenedor;
    this.rayos = 'secciones'; this.magnitud = 'Tf'; this.filaElegida = -1; this.avance = 0;
    const r = this.renderer = new THREE.WebGLRenderer({ antialias: true });
    r.setPixelRatio(Math.min(devicePixelRatio, 2));
    r.shadowMap.enabled = true; r.shadowMap.type = THREE.PCFShadowMap;
    r.toneMapping = THREE.NeutralToneMapping;
    contenedor.appendChild(r.domElement);
    this.escena = new THREE.Scene();
    this.camara = new THREE.PerspectiveCamera(42, 1, 0.1, 500);
    this.control = new OrbitControls(this.camara, r.domElement);
    Object.assign(this.control, { enableDamping: true, dampingFactor: 0.09, maxPolarAngle: 1.53, minDistance: 2, maxDistance: 130 });
    this.control.addEventListener('start', () => { this.vuelo = null; });
    this.rayo = new THREE.Raycaster();
    this.construir();
    this.irA('general', true);
    new ResizeObserver(() => this.ajustar()).observe(contenedor);
    this.ajustar();
  }

  ajustar() {
    const { clientWidth: w, clientHeight: h } = this.contenedor;
    if (!w || !h) return;
    this.renderer.setSize(w, h);
    this.camara.aspect = w / h;
    this.camara.fov = w / h < 1 ? 60 : 42;   // en vertical hace falta más campo para que quepa el captador
    this.camara.updateProjectionMatrix();
  }

  construir() {
    const e = this.escena;
    // Cielo en degradado; también es lo que reflejan los espejos
    const cielo = new THREE.Mesh(new THREE.SphereGeometry(240, 32, 24), new THREE.ShaderMaterial({
      side: THREE.BackSide, depthWrite: false, fog: false,
      uniforms: { dia: { value: 1 } },
      vertexShader: 'varying vec3 d; void main(){ d = normalize(position); gl_Position = projectionMatrix*modelViewMatrix*vec4(position,1.); }',
      fragmentShader: `varying vec3 d; uniform float dia; void main(){
        float h = clamp(d.y, 0., 1.);
        vec3 c = mix(vec3(.80,.87,.90), vec3(.16,.40,.66), pow(h, .55));
        c = mix(vec3(.05,.08,.13), c, dia);
        gl_FragColor = vec4(c, 1.);
        #include <colorspace_fragment>
      }`,
    }));
    this.cielo = cielo;
    const pmrem = new THREE.PMREMGenerator(this.renderer), aux = new THREE.Scene();
    aux.add(cielo);
    const sueloAux = new THREE.Mesh(new THREE.CircleGeometry(200, 24).rotateX(-Math.PI / 2),
      new THREE.MeshBasicMaterial({ color: 0x8f938c }));
    sueloAux.position.y = -3; aux.add(sueloAux);
    e.environment = pmrem.fromScene(aux, 0, 0.1, 500).texture;
    e.add(cielo);
    e.fog = new THREE.Fog(0xcfdde4, 110, 235);

    const suelo = new THREE.Mesh(new THREE.CircleGeometry(230, 48).rotateX(-Math.PI / 2),
      new THREE.MeshStandardMaterial({ color: 0xa9aba2, roughness: 1, envMapIntensity: 0.5 }));
    suelo.receiveShadow = true; e.add(suelo);
    const losa = new THREE.Mesh(new THREE.BoxGeometry(27, 0.12, 74),
      new THREE.MeshStandardMaterial({ color: 0xc9cac3, roughness: 0.95, envMapIntensity: 0.5 }));
    losa.position.set(-5.5, 0.06, 0); losa.receiveShadow = true; e.add(losa);

    this.luz = new THREE.DirectionalLight(0xfff3dc, 3);
    this.luz.castShadow = true;
    this.luz.shadow.mapSize.set(2048, 2048);
    Object.assign(this.luz.shadow.camera, { left: -38, right: 38, top: 38, bottom: -38, near: 20, far: 170 });
    this.luz.shadow.bias = -0.0006; this.luz.shadow.normalBias = 0.04;
    e.add(this.luz, this.luz.target);
    this.ambiente = new THREE.HemisphereLight(0xdcebf5, 0x8d8b80, 0.7); e.add(this.ambiente);

    this.construirEspejos(); this.construirEstructura(); this.construirTubos();
    this.construirRayos(); this.construirSol(); this.construirBrujula();
  }

  construirEspejos() {
    const largo = longitud / espejosPorFila;
    const m = this.espejos = new THREE.InstancedMesh(new THREE.BoxGeometry(semiancho * 2, 0.02, largo - 0.12),
      new THREE.MeshStandardMaterial({ color: 0xffffff, metalness: 0.96, roughness: 0.07, envMapIntensity: 1.25 }),
      XE.length * espejosPorFila);
    m.castShadow = m.receiveShadow = true;
    m.frustumCulled = false;
    this.escena.add(m);
  }

  construirEstructura() {
    const acero = new THREE.MeshStandardMaterial({ color: 0x7d878c, metalness: 0.5, roughness: 0.55 });
    const piezas = [];
    const barra = (a, b, r) => piezas.push([new THREE.Vector3(...a), new THREE.Vector3(...b), r]);
    for (let i = 0; i <= 8; i++) {
      const z = -MEDIO + i * 8;
      barra([-4, BASE - 0.32, z], [4, BASE - 0.32, z], 0.07);
      for (const x of [-4, 0, 4]) barra([x, 0, z], [x, BASE - 0.32, z], 0.06);
      for (const s of [-1, 1]) barra([4 * s, BASE - 0.32, z], [0.32 * s, ALTO + 0.38, z], 0.045);
      for (const x of XE) barra([x, BASE - 0.32, z], [x, BASE - 0.03, z], 0.03);
    }
    for (const x of XE) barra([x, BASE - 0.04, -MEDIO], [x, BASE - 0.04, MEDIO], 0.03);
    const malla = new THREE.InstancedMesh(new THREE.CylinderGeometry(1, 1, 1, 8), acero, piezas.length);
    piezas.forEach(([a, b, r], i) => malla.setMatrixAt(i, matrizBarra(a, b, r)));
    malla.castShadow = malla.receiveShadow = true;
    this.escena.add(malla);

    // Carcasa del receptor con el reflector secundario; translúcida para ver el tubo desde arriba
    const s = new THREE.Shape([[-0.32, 0], [-0.17, 0.27], [0.17, 0.27], [0.32, 0], [0.3, 0], [0.155, 0.25],
      [-0.155, 0.25], [-0.3, 0]].map(p => new THREE.Vector2(...p)));
    const carcasa = new THREE.Mesh(new THREE.ExtrudeGeometry(s, { depth: longitud, bevelEnabled: false }),
      new THREE.MeshStandardMaterial({ color: 0x8c989e, transparent: true, opacity: 0.2, depthWrite: false, side: THREE.DoubleSide, roughness: 0.4 }));
    carcasa.position.set(0, ALTO - 0.02, -MEDIO); carcasa.renderOrder = 2;
    this.escena.add(carcasa);
  }

  construirTubos() {
    const material = new THREE.MeshBasicMaterial({ vertexColors: true, toneMapped: false, fog: false });
    const absorbedor = new CurvaTuberia([[0, ALTO, MEDIO], [0, ALTO, 0], [0, ALTO, -MEDIO]], longitud, 0.1);
    const tuberia = new CurvaTuberia(TRAZADO, N_SISTEMA - N_CAPTADOR);
    this.tubos = [[absorbedor, 128, R_TUBO, 0, N_CAPTADOR], [tuberia, 570, R_TUBERIA, N_CAPTADOR, N_SISTEMA]]
      .map(([curva, tramos, radio, ini, fin]) => {
        const g = new THREE.TubeGeometry(curva, tramos, radio, 10);
        g.setAttribute('color', new THREE.BufferAttribute(new Float32Array(g.attributes.position.count * 3), 3));
        const malla = new THREE.Mesh(g, material);
        malla.castShadow = true;
        malla.userData = { curva, tramos, ini, fin };
        this.escena.add(malla);
        return malla;
      });
    // Apoyos de la tubería
    const n = 34, apoyos = new THREE.InstancedMesh(new THREE.BoxGeometry(0.5, 0.42, 0.22),
      new THREE.MeshStandardMaterial({ color: 0xb4b3aa, roughness: 1 }), n), m = new THREE.Matrix4();
    for (let i = 0; i < n; i++) {
      const p = tuberia.getPoint((14 + i * 5.2) / (N_SISTEMA - N_CAPTADOR));
      apoyos.setMatrixAt(i, m.makeTranslation(p.x, 0.3, p.z));
    }
    apoyos.receiveShadow = true; this.escena.add(apoyos);
    // Anillos que avanzan con el fluido
    this.anillos = new THREE.InstancedMesh(new THREE.TorusGeometry(1, 0.2, 8, 18),
      new THREE.MeshBasicMaterial({ color: 0xffffff }), 32);
    this.anillos.frustumCulled = false;
    this.escena.add(this.anillos);
  }

  construirRayos() {
    const g = new THREE.CylinderGeometry(1, 1, 1, 6, 1, true), max = XE.length * espejosPorFila;
    const crear = (color, opacity) => {
      const m = new THREE.InstancedMesh(g, new THREE.MeshBasicMaterial({ color, transparent: true, opacity, toneMapped: false, depthWrite: false }), max);
      m.frustumCulled = false; m.renderOrder = 3; m.userData.opacidad = opacity; this.escena.add(m); return m;
    };
    this.incidentes = crear(0xffd34d, 0.55);
    this.reflejados = crear(0xff9d1f, 0.8);
    this.perdidos = crear(0xc2185b, 0.85);
  }

  construirSol() {
    this.sol = new THREE.Mesh(new THREE.SphereGeometry(1.15, 24, 16), new THREE.MeshBasicMaterial({ color: 0xfff2b8, toneMapped: false, fog: false }));
    const halo = new THREE.Sprite(new THREE.SpriteMaterial({ map: texturaHalo(), transparent: true, depthWrite: false, fog: false }));
    halo.scale.setScalar(9); this.sol.add(halo);
    this.arco = new THREE.Line(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: 0xffffff, transparent: true, opacity: 0.75, fog: false }));
    this.escena.add(this.sol, this.arco);
  }

  construirBrujula() {
    this.cardinales = new THREE.Group(); this.escena.add(this.cardinales);
  }

  /** Dirección (x, y, z de escena) de un punto del cielo. */
  direccion(altura, azimut) {
    const a = azimut + this.orientacion;
    return new THREE.Vector3(Math.cos(altura) * Math.cos(a), Math.sin(altura), -Math.cos(altura) * Math.sin(a));
  }

  /** Recorrido del sol y rosa de los vientos: cambian con la fecha. */
  fijarDia(ang, p) {
    this.orientacion = p.orientacion;
    const puntos = [];
    for (let ts = 4; ts <= 20; ts += 0.1) {
      const { altura, azimut } = posicionSol(ts, ang, p.latitud);
      if (altura > 0) puntos.push(this.direccion(altura, azimut).multiplyScalar(RADIO_CIELO));
    }
    this.arco.geometry.dispose();
    this.arco.geometry = new THREE.BufferGeometry().setFromPoints(puntos);
    this.cardinales.clear();
    for (const [letra, az] of [['S', 0], ['E', Math.PI / 2], ['N', Math.PI], ['O', -Math.PI / 2]]) {
      const plano = new THREE.Mesh(new THREE.PlaneGeometry(5, 5), new THREE.MeshBasicMaterial({ map: texturaLetra(letra), transparent: true, depthWrite: false }));
      plano.rotation.set(-Math.PI / 2, 0, Math.PI / 2 + Math.atan2(-this.direccion(0, 0).z, this.direccion(0, 0).x));
      plano.position.copy(this.direccion(0, az).multiplyScalar(44)).setY(0.05);
      this.cardinales.add(plano);
    }
  }

  /**
   * estado: { optica, Tf, Tm, min, max, irradiancia, enfoque }
   * Tf y Tm son vectores de 254 valores; min y max, los límites de la escala de color.
   */
  actualizar(estado) {
    this.estado = estado;
    const { optica: o, enfoque, irradiancia } = estado, m = new THREE.Matrix4();
    // Sol, luz y cielo
    const d = this.direccion(o.altura, o.azimut), dia = THREE.MathUtils.smoothstep(o.altura, -0.1, 0.12);
    this.sol.position.copy(d).multiplyScalar(RADIO_CIELO);
    this.sol.visible = o.altura > -0.05;
    this.luz.position.copy(d).multiplyScalar(85);
    this.luz.intensity = o.altura > 0 ? 3.1 * Math.min(1, irradiancia / 900) * dia : 0;
    this.ambiente.intensity = 0.15 + 0.55 * dia;
    this.escena.environmentIntensity = 0.12 + 0.88 * dia;
    this.cielo.material.uniforms.dia.value = dia;
    this.escena.fog.color.setRGB(0.05, 0.08, 0.13).lerp(new THREE.Color(0xcfdde4), dia);

    // Espejos: giro alrededor del eje longitudinal con la inclinación del modelo
    const largo = longitud / espejosPorFila, color = new THREE.Color();
    for (let f = 0; f < XE.length; f++) for (let k = 0; k < espejosPorFila; k++) {
      const i = f * espejosPorFila + k;
      m.makeRotationZ(-o.inclinacion[f]).setPosition(XE[f], BASE, MEDIO - (k + 0.5) * largo);
      this.espejos.setMatrixAt(i, m);
      this.espejos.setColorAt(i, color.set(f === this.filaElegida ? 0x7fd0ff : 0xe9f1f5));
    }
    this.espejos.instanceMatrix.needsUpdate = true;
    this.espejos.instanceColor.needsUpdate = true;
    this.dibujarRayos(o, enfoque, irradiancia);
    this.colorearTubos(estado);
  }

  dibujarRayos(o, enfoque, irradiancia) {
    const mallas = [this.incidentes, this.reflejados, this.perdidos], n = [0, 0, 0];
    const activo = this.rayos !== 'ninguno' && o.altura > 0 && irradiancia > 0;
    const todos = this.rayos === 'todos', grosor = todos ? 0.014 : 0.024;
    const largo = longitud / espejosPorFila;
    const estadoLegacy = this.estado.legacy;
    let tapados = 0;
    const sol = new THREE.Vector3(o.sol[0], o.sol[1], -o.sol[2]);
    for (let f = 0; activo && f < XE.length; f++) {
      if (this.filaElegida >= 0 && f !== this.filaElegida) continue;
      const normal = new THREE.Vector3(Math.sin(o.inclinacion[f]), Math.cos(o.inclinacion[f]), 0);
      const r = normal.clone().multiplyScalar(2 * normal.dot(sol)).sub(sol);
      for (let k = 0; k < espejosPorFila; k++) {
        if (!todos && this.filaElegida < 0 && k !== 0 && k !== 7 && k !== 15) continue;
        const a = new THREE.Vector3(XE[f], BASE, MEDIO - (k + 0.5) * largo);
        const arriba = a.clone().addScaledVector(sol, 9 / Math.max(0.25, sol.y));
        mallas[0].setMatrixAt(n[0]++, matrizBarra(a, arriba, grosor));
        // Centro del espejo en sombra de la fila vecina (el dato no es fiable en legacy con el sol al norte del eje)
        if (!(o.solAlNorte && estadoLegacy) && Math.abs(o.sombra[f]) > semiancho) { tapados++; continue; }
        const t = r.y > 0.05 ? alturaTubo / r.y : 7;
        const b = a.clone().addScaledVector(r, t);
        const capta = r.y > 0.05 && Math.abs(b.x) < ACERTAR && Math.abs(b.z) <= MEDIO && enfoque > 0;
        if (capta) mallas[1].setMatrixAt(n[1]++, matrizBarra(a, b, grosor));
        else mallas[2].setMatrixAt(n[2]++, matrizBarra(a, a.clone().addScaledVector(r, t * 1.35), grosor));
      }
    }
    const brillo = 0.35 + 0.65 * Math.min(1, irradiancia / 900);
    mallas.forEach((q, i) => {
      q.count = n[i]; q.visible = n[i] > 0; q.instanceMatrix.needsUpdate = true;
      q.material.opacity = q.userData.opacidad * brillo;
    });
    this.recuento = { reflejados: n[1], perdidos: n[2] + tapados };
  }

  colorearTubos(estado) {
    const { min, max } = estado, T = estado[this.magnitud], rgb = [0, 0, 0], c = new THREE.Color();
    for (const malla of this.tubos) {
      const { tramos, ini, fin } = malla.userData, at = malla.geometry.attributes.color;
      for (let i = 0; i <= tramos; i++) {
        const n = Math.min(fin - 1, ini + Math.floor(i / tramos * (fin - ini)));
        // Desde el nodo 135 el modelo no integra el metal: se pinta en gris en vez de dar un valor
        if (this.magnitud === 'Tm' && n >= FIN_METAL) rgb.splice(0, 3, ...GRIS_SIN_CALCULO);
        else colorTemperatura(T[n], min, max, rgb);
        c.setRGB(rgb[0] / 255, rgb[1] / 255, rgb[2] / 255, THREE.SRGBColorSpace);
        for (let k = 0; k <= 10; k++) at.setXYZ(i * 11 + k, c.r, c.g, c.b);
      }
      at.needsUpdate = true;
    }
  }

  /** Mueve los anillos: metros recorridos en el absorbedor; en la tubería, según su sección. */
  avanzarFluido(metros, p) {
    this.avance += metros;
    const [abs, tub] = this.tubos.map(t => t.userData.curva), m = new THREE.Matrix4(), q = new THREE.Quaternion();
    const eje = new THREE.Vector3(0, 0, 1), P = new THREE.Vector3();
    const poner = (i, curva, t, r) => {
      const h = 0.001, a = curva.getPoint(Math.max(0, t - h)), b = curva.getPoint(Math.min(1, t + h));
      curva.getPoint(t, P); q.setFromUnitVectors(eje, b.sub(a).normalize());
      this.anillos.setMatrixAt(i, m.compose(P, q, new THREE.Vector3(r, r, r)));
    };
    for (let i = 0; i < 8; i++) poner(i, abs, ((i * 8 + this.avance) % 64) / 64, R_TUBO * 1.12);
    const largo = N_SISTEMA - N_CAPTADOR, v = p.Af / (p.Af2 * 0.9);
    for (let i = 0; i < 24; i++) poner(i + 8, tub, ((i * largo / 24 + this.avance * v) % largo) / largo, R_TUBERIA * 1.12);
    this.anillos.instanceMatrix.needsUpdate = true;
  }

  /** Qué hay bajo el puntero: { fila } o { nodo }. */
  señalar(x, y) {
    const r = this.renderer.domElement.getBoundingClientRect();
    this.rayo.setFromCamera(new THREE.Vector2((x - r.left) / r.width * 2 - 1, 1 - (y - r.top) / r.height * 2), this.camara);
    this.espejos.computeBoundingSphere();
    const g = this.rayo.intersectObjects([this.espejos, ...this.tubos])[0];
    if (!g) return null;
    if (g.object === this.espejos) return { fila: Math.floor(g.instanceId / espejosPorFila) };
    const { ini, fin } = g.object.userData;
    return { nodo: Math.min(fin - 1, ini + Math.floor(g.uv.x * (fin - ini))) };
  }

  /** Posición en pantalla de un nodo del lazo, o null si no se ve. */
  proyectarNodo(n, alza = 0.7) {
    const t = this.tubos[n < N_CAPTADOR ? 0 : 1].userData;
    const p = t.curva.getPoint((n - t.ini) / (t.fin - 1 - t.ini)); p.y += alza; p.project(this.camara);
    if (p.z > 1 || Math.abs(p.x) > 0.98 || Math.abs(p.y) > 0.96) return null;
    return [(p.x + 1) / 2 * this.contenedor.clientWidth, (1 - p.y) / 2 * this.contenedor.clientHeight];
  }

  irA(vista, directo = false) {
    const v = VISTAS[vista], pos = new THREE.Vector3(...v.pos), mira = new THREE.Vector3(...v.mira);
    if (directo) { this.camara.position.copy(pos); this.control.target.copy(mira); this.control.update(); this.vuelo = null; }
    else this.vuelo = { t: 0, p0: this.camara.position.clone(), m0: this.control.target.clone(), pos, mira };
  }

  dibujar(dt = 0) {
    if (this.vuelo) {
      const v = this.vuelo; v.t = Math.min(1, v.t + dt / 0.9);
      const s = v.t * v.t * (3 - 2 * v.t);
      this.camara.position.lerpVectors(v.p0, v.pos, s); this.control.target.lerpVectors(v.m0, v.mira, s);
      if (v.t === 1) this.vuelo = null;
    }
    this.control.update();
    this.renderer.render(this.escena, this.camara);
  }
}

const ARRIBA = new THREE.Vector3(0, 1, 0);
function matrizBarra(a, b, r) {
  const d = b.clone().sub(a), l = d.length();
  return new THREE.Matrix4().compose(a.clone().add(b).multiplyScalar(0.5),
    new THREE.Quaternion().setFromUnitVectors(ARRIBA, d.divideScalar(l)), new THREE.Vector3(r, l, r));
}
function lienzo(n) { const c = document.createElement('canvas'); c.width = c.height = n; return [c, c.getContext('2d')]; }
function texturaHalo() {
  const [c, g] = lienzo(128), d = g.createRadialGradient(64, 64, 0, 64, 64, 64);
  d.addColorStop(0, 'rgba(255,240,180,.95)'); d.addColorStop(0.3, 'rgba(255,226,140,.4)'); d.addColorStop(1, 'rgba(255,226,140,0)');
  g.fillStyle = d; g.fillRect(0, 0, 128, 128);
  return new THREE.CanvasTexture(c);
}
function texturaLetra(letra) {
  const [c, g] = lienzo(128);
  g.fillStyle = 'rgba(32,46,54,.72)'; g.font = '600 92px system-ui, sans-serif'; g.textAlign = 'center'; g.textBaseline = 'middle';
  g.fillText(letra, 64, 70);
  const t = new THREE.CanvasTexture(c); t.colorSpace = THREE.SRGBColorSpace; return t;
}
