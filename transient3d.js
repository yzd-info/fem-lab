/* =====================================================================
   transient3d.js — Time Dependent "Space–time" görünümü: T_h(x, t) yüzeyi (Three.js, yalnız istenince yüklenir).
   Neden ayrı modül (fem_sim3d.js değil): o dosya durağan problemin sözleşmesine bağlıdır; ona dokunulmaz.
   HESAP YAPMAZ: köşe konumları transient_data.surfaceGeometry'den, kırmızı kesit transient_data.curve'den gelir.
   Eksenler: X = uzay, Y = sıcaklık, Z = zaman (t = 0 önde, t sona doğru arkaya). Koyu çizgiler hesaplanmış zaman
   düzeyleridir; aradaki yüzey parçaları yalnız görsel doldurmadır. Sürekli çizim döngüsü yok: yalnız değişince çizilir.
   Bölüm haritası: 1. kurulum · 2. malzeme ve yazı · 3. yüzey · 4. seçili zaman kesiti ve düğüm geçmişi ·
   5. tıklama · 6. dış arayüz
   ===================================================================== */
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { Line2 } from 'three/addons/lines/Line2.js';
import { LineMaterial } from 'three/addons/lines/LineMaterial.js';
import { LineGeometry } from 'three/addons/lines/LineGeometry.js';

const canvasHeight = (w) => (w < 500 ? 300 : 440);

export function createSurface3D(host, { onPick = null } = {}) {
  /* ---------- 1. KURULUM ---------- */
  const probe = document.createElement('canvas');
  if (!(probe.getContext('webgl2') || probe.getContext('webgl'))) throw new Error('WebGL is not available in this browser');
  const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
  renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
  renderer.domElement.setAttribute('role', 'img');
  renderer.domElement.setAttribute('aria-label', 'Space–time surface of the computed temperature');
  host.replaceChildren(renderer.domElement);
  const scene = new THREE.Scene(), base = new THREE.Group(), cursor = new THREE.Group();
  scene.add(base, cursor);
  const camera = new THREE.PerspectiveCamera(32, 1, 0.1, 500);
  const controls = new OrbitControls(camera, renderer.domElement);
  controls.addEventListener('change', requestRender);
  let frameId = 0, baseKey = '', cameraSet = false, width = 0, geometry = null, surfaceMesh = null, preset = 'space';

  function requestRender() {
    if (frameId) return;
    frameId = requestAnimationFrame(() => { frameId = 0; renderer.render(scene, camera); });
  }
  function resize() {
    const w = Math.max(260, host.clientWidth), h = canvasHeight(w);
    if (!host.clientWidth || w === width) return;
    width = w;
    renderer.setSize(w, h);
    camera.aspect = w / h;
    camera.updateProjectionMatrix();
    for (const group of [base, cursor]) group.traverse((o) => o.material?.resolution?.set(w, h));
    requestRender();
  }
  new ResizeObserver(resize).observe(host);
  /* Eski geometri, malzeme ve dokular GPU'dan bırakılır (oynatmada her karede kesit yeniden kurulur). */
  function clear(group) {
    group.traverse((o) => { o.geometry?.dispose(); for (const m of [].concat(o.material || [])) { m.map?.dispose(); m.dispose(); } });
    group.clear();
  }

  /* ---------- 2. MALZEME VE YAZI ---------- */
  const css = (name) => getComputedStyle(document.documentElement).getPropertyValue(name).trim() || '#888';
  const color = (name) => new THREE.Color(css(name));
  const vec = (x, y, z) => new THREE.Vector3(x, y, z);
  const thin = (points, name, opacity = 1) => new THREE.Line(new THREE.BufferGeometry().setFromPoints(points),
    new THREE.LineBasicMaterial({ color: color(name), transparent: opacity < 1, opacity }));
  function fat(points, name, widthPx) {
    const g = new LineGeometry();
    g.setPositions(points.flatMap((q) => [q.x, q.y, q.z]));
    const m = new LineMaterial({ color: color(name), linewidth: widthPx });
    m.resolution.set(width || 600, canvasHeight(width || 600));
    return new Line2(g, m);
  }
  function label(text, position, size = 0.5) {
    const c = document.createElement('canvas'), ctx = c.getContext('2d'), px = 48, font = `${px}px "IBM Plex Mono", ui-monospace, monospace`;
    ctx.font = font;
    c.width = Math.ceil(ctx.measureText(text).width) + 16; c.height = px + 16;
    ctx.font = font; ctx.fillStyle = css('--ink-2'); ctx.textBaseline = 'middle';
    ctx.fillText(text, 8, c.height / 2);
    const map = new THREE.CanvasTexture(c);
    map.colorSpace = THREE.SRGBColorSpace;
    const sprite = new THREE.Sprite(new THREE.SpriteMaterial({ map, transparent: true, depthWrite: false }));
    sprite.scale.set(size * c.width / c.height, size, 1);
    sprite.position.copy(position);
    return sprite;
  }

  const HIDDEN_AXIS = { front: 't', side: 'x', top: 'T' };
  const showAxes = () => base.traverse((o) => { if (o.userData.axis) o.visible = o.userData.axis !== HIDDEN_AXIS[preset]; });

  /* ---------- 3. YÜZEY ---------- */
  function buildSurface(view) {
    clear(base);
    const { surf, geometry: g } = view, { size } = g;
    const low = color('--c-ref'), mid = color('--c-err'), high = color('--c-fem'), colors = [];
    for (const u of g.units) {
      const t = Math.min(1, Math.max(0, u)), c = t < 0.5 ? low.clone().lerp(mid, 2 * t) : mid.clone().lerp(high, 2 * t - 1);
      colors.push(c.r, c.g, c.b);
    }
    const mesh = new THREE.BufferGeometry();
    mesh.setAttribute('position', new THREE.Float32BufferAttribute(g.positions, 3));
    mesh.setAttribute('color', new THREE.Float32BufferAttribute(colors, 3));
    mesh.setIndex(g.index);
    surfaceMesh = new THREE.Mesh(mesh, new THREE.MeshBasicMaterial({ vertexColors: true, side: THREE.DoubleSide, transparent: true, opacity: 0.62,
      polygonOffset: true, polygonOffsetFactor: 1, polygonOffsetUnits: 1 }));
    base.add(surfaceMesh);
    const vertex = (r, c) => { const q = 3 * (r * g.cols + c); return vec(g.positions[q], g.positions[q + 1], g.positions[q + 2]); };
    /* Hesaplanmış zaman düzeyleri (en çok ~25 çizgi, ilk ve son dahil). */
    const stride = Math.max(1, Math.ceil((g.rows - 1) / 24));
    for (let r = 0; r < g.rows; r += r + stride > g.rows - 1 && r < g.rows - 1 ? g.rows - 1 - r : stride)
      base.add(thin(Array.from({ length: g.cols }, (_, c) => vertex(r, c)), '--ink', 0.38));
    /* Eleman sınırları: x = x_e boyunca zaman çizgileri (ağ). */
    if (view.showMesh) for (const c of surf.elementColumns) base.add(thin(Array.from({ length: g.rows }, (_, r) => vertex(r, c)), '--c-mesh', 0.9));
    /* Eksenler ve uç değerleri. */
    const x0 = -size.x / 2, x1 = size.x / 2, front = size.z / 2, back = -size.z / 2;
    for (const [a, b] of [[vec(x0, 0, front), vec(x1, 0, front)], [vec(x0, 0, front), vec(x0, 0, back)], [vec(x0, 0, front), vec(x0, size.y, front)], [vec(x1, 0, front), vec(x1, 0, back)], [vec(x0, 0, back), vec(x1, 0, back)]])
      base.add(thin([a, b], '--c-mesh', 0.8));
    const { labels } = view;
    /* Etiketler eksenine göre işaretlenir: bakış yönüne denk gelen eksenin yazıları üst üste yığılır, o bakışta gizlenir. */
    const add = (axis, ...sprites) => { for (const sprite of sprites) { sprite.userData.axis = axis; base.add(sprite); } };
    add('x', label(labels.x[0], vec(x0, -0.35, front + 0.35)), label(labels.x[1], vec(x1, -0.35, front + 0.35)), label('x', vec(0, -0.65, front + 0.7), 0.68));
    add('t', label(`t = ${labels.t[0]}`, vec(x1 + 0.9, 0, front)), label(`t = ${labels.t[1]}`, vec(x1 + 0.9, 0, back)), label('t', vec(x1 + 1.1, 0, 0), 0.68));
    add('T', label(labels.T[0], vec(x0 - 0.9, 0, front)), label(labels.T[1], vec(x0 - 0.9, size.y, front)), label('T', vec(x0 - 0.9, size.y / 2, front), 0.68));
    showAxes();
  }

  /* ---------- 4. SEÇİLİ ZAMAN KESİTİ ---------- */
  function buildCursor(view) {
    clear(cursor);
    const { map, size } = view.geometry, z = map.z(view.time);
    for (const seg of view.curve) cursor.add(fat(seg.x.map((x, i) => vec(map.x(x), map.y(seg.T[i]), z)), '--c-fem', 4));
    cursor.add(thin([vec(-size.x / 2, 0, z), vec(size.x / 2, 0, z), vec(size.x / 2, size.y, z), vec(-size.x / 2, size.y, z), vec(-size.x / 2, 0, z)], '--c-fem', 0.35));
    /* Seçili düğümün zaman geçmişi: yüzeyin o düğüme ait köşe sütunu (hesaplanmış satırlar). */
    const g = view.geometry;
    if (view.nodeColumn >= 0 && view.nodeColumn < g.cols) cursor.add(fat(Array.from({ length: g.rows }, (_, r) => {
      const q = 3 * (r * g.cols + view.nodeColumn);
      return vec(g.positions[q], g.positions[q + 1], g.positions[q + 2]);
    }), '--ink', 2.5));
    if (view.nodes.length <= 97) for (const q of view.nodes) {
      const dot = new THREE.Mesh(new THREE.SphereGeometry(view.nodes.length > 33 ? 0.05 : 0.09, 12, 8), new THREE.MeshBasicMaterial({ color: color('--ink') }));
      dot.position.set(map.x(q.x), map.y(q.T), z);
      cursor.add(dot);
    }
  }

  /* ---------- 5. TIKLAMA ----------
     Sürükleme döndürmedir; imleç 4 pikselden az oynadıysa tıklamadır. Işın yüzeyle kesiştirilir; kesişimin dünya
     koordinatı doğrusal dönüşümün tersiyle (x, t) olur. Sıcaklık BURADAN okunmaz: çağıran en yakın hesaplanmış zaman
     düzeyinde çözücünün ara değerlemesini kullanır. */
  const ray = new THREE.Raycaster();
  let down = null;
  renderer.domElement.addEventListener('pointerdown', (e) => { down = [e.clientX, e.clientY]; });
  renderer.domElement.addEventListener('pointerup', (e) => {
    if (!down || !onPick || !surfaceMesh || Math.hypot(e.clientX - down[0], e.clientY - down[1]) > 4) return;
    const box = renderer.domElement.getBoundingClientRect();
    ray.setFromCamera(new THREE.Vector2((e.clientX - box.left) / box.width * 2 - 1, -((e.clientY - box.top) / box.height) * 2 + 1), camera);
    const hit = ray.intersectObject(surfaceMesh)[0];
    if (!hit) return;
    const { size } = geometry, L = geometry.domain.L, tEnd = geometry.domain.tEnd;
    onPick((hit.point.x / size.x + 0.5) * L, (0.5 - hit.point.z / size.z) * tEnd);
  });

  /* ---------- 6. DIŞ ARAYÜZ ---------- */
  /* Hazır bakışlar: uzay görünümü, T–x (önden), T–t (yandan), x–t haritası (üstten; yükseklik yalnız renkle okunur). */
  const DIRECTIONS = { space: [0.45, 0.62, 1], front: [0, 0.04, 1], side: [1, 0.04, 0.0001], top: [0, 1, 0.0001] };
  function resetCamera() {
    if (!geometry) return;
    const { size } = geometry;
    /* Uzaklık kutunun köşelerinden hesaplanır: bütün eksen etiketleri (kenar payı dahil) her en-boy oranında tuvalde kalsın. */
    controls.target.set(0, size.y * 0.4, 0);
    const direction = vec(...DIRECTIONS[preset]).normalize(), corners = [];
    for (const x of [-size.x / 2 - 1.4, size.x / 2 + 1.8]) for (const y of [-0.8, size.y + 0.3]) for (const z of [-size.z / 2, size.z / 2 + 0.9]) corners.push(vec(x, y, z));
    let distance = 8;
    const fits = () => {
      camera.position.copy(direction).multiplyScalar(distance).add(controls.target);
      camera.lookAt(controls.target);
      camera.updateMatrixWorld();
      return corners.every((c) => { const q = c.clone().project(camera); return Math.abs(q.x) <= 0.97 && Math.abs(q.y) <= 0.95; });
    };
    while (!fits() && distance < 200) distance *= 1.04;
    controls.update();
    showAxes();
    requestRender();
  }
  return {
    update(view) {
      geometry = view.geometry;
      resize();
      if (view.key !== baseKey) { baseKey = view.key; buildSurface(view); }
      buildCursor(view);
      if (!cameraSet && width) { cameraSet = true; preset = view.camera || 'space'; resetCamera(); }
      else if (view.camera && view.camera !== preset) { preset = view.camera; resetCamera(); }
      host.dataset.rows = String(view.geometry.rows);
      host.dataset.time = String(view.time);
      requestRender();
    },
    resetCamera
  };
}
