
(() => {
const MESES = ['Jan','Fev','Mar','Abr','Mai','Jun','Jul','Ago','Set','Out','Nov','Dez'];
const NDAY = [17,47,75,105,135,162,198,228,258,288,318,344];
const DIAS = [31,28,31,30,31,30,31,31,30,31,30,31];
const LON0 = -73.949, LAT0 = -33.7005, NX = 393, NY = 391;
const SERIES = [
  {id:'ghi', nome:'Global horizontal (Atlas)', cor:'--s1'},
  {id:'dni', nome:'Direta normal (Atlas)', cor:'--s2'},
  {id:'til', nome:'Fixo inclinado na latitude (Atlas)', cor:'--s3'},
  {id:'one', nome:'Tracker 1 eixo (calculado)', cor:'--s4'},
  {id:'two', nome:'Tracker 2 eixos (calculado)', cor:'--s5'},
];
const visible = {ghi:true, dni:true, til:true, one:true, two:true};
let N = 0, U = null, GRID = null, current = null, gmap = null, marker = null;

// ---------- data ----------
async function loadData(){
  const b64 = document.getElementById('atlas').textContent.trim();
  const bin = Uint8Array.from(atob(b64), c => c.charCodeAt(0));
  const ds = new Blob([bin]).stream().pipeThrough(new DecompressionStream('gzip'));
  const buf = await new Response(ds).arrayBuffer();
  U = new Uint16Array(buf);
  N = U.length / 41;
  GRID = new Int32Array(NX*NY).fill(-1);
  for (let p=0;p<N;p++) GRID[U[N+p]*NX + U[p]] = p;
}
const val = (p, ds, col) => U[(2 + ds*13 + col)*N + p]; // ds 0=GHI 1=DNI 2=TILT; col 0=anual,1..12
function nearest(lat, lon){
  const fx = (lon-LON0)/0.1, fy = (lat-LAT0)/0.1;
  const cx = Math.round(fx), cy = Math.round(fy);
  let best=-1, bd=1e9;
  for (let dy=-1;dy<=1;dy++) for (let dx=-1;dx<=1;dx++){
    const x=cx+dx, y=cy+dy;
    if (x<0||y<0||x>=NX||y>=NY) continue;
    const p = GRID[y*NX+x]; if (p<0) continue;
    const d=(x-fx)**2+(y-fy)**2; if (d<bd){bd=d;best=p;}
  }
  return best;
}

// ---------- model ----------
const rad = d => d*Math.PI/180;
function dayHSP(lat, n, H, Hdni, rho, lim, axt){
  const phi=rad(lat), dec=rad(23.45)*Math.sin(rad(360*(284+n)/365));
  const I0n = 1367*(1+0.033*Math.cos(rad(360*n/365)));
  const ws = Math.acos(Math.max(-1,Math.min(1,-Math.tan(phi)*Math.tan(dec))));
  const dt = 5/60, dw = rad(dt*15);
  const pts=[];
  for (let w=-ws+dw/2; w<ws; w+=dw){
    const cz = Math.max(0, Math.sin(phi)*Math.sin(dec)+Math.cos(phi)*Math.cos(dec)*Math.cos(w));
    pts.push({w, cz, sE:-Math.cos(dec)*Math.sin(w), sN:Math.cos(phi)*Math.sin(dec)-Math.sin(phi)*Math.cos(dec)*Math.cos(w)});
  }
  let shS=0, rdS=0;
  for (const p of pts){ p.sh = I0n*Math.pow(0.7, Math.pow(1/Math.max(p.cz,0.02),0.678)); shS+=p.sh; p.rd=Math.max(0,Math.cos(p.w)-Math.cos(ws)); rdS+=p.rd; }
  let Hb=0;
  for (const p of pts){ p.dni = p.sh*Hdni/(shS*dt); Hb += p.dni*p.cz*dt; }
  const Hd = Math.max(H-Hb, 0.05*H);
  for (const p of pts){ p.dhi = p.rd*Hd/(rdS*dt); p.ghi = p.dni*p.cz+p.dhi; p.ai=p.dni/I0n; p.czc=Math.max(p.cz,0.0872); }
  const d = lat<0 ? 1 : -1, b = Math.abs(phi), ba = rad(axt), L = rad(lim);
  const n0N = d*Math.sin(ba), n0U = Math.cos(ba);
  let fx=0, one=0, two=0;
  const G = (p,nE,nN,nU) => { const ci=Math.max(0,p.sE*nE+p.sN*nN+p.cz*nU);
    return p.dni*ci + p.dhi*((1-p.ai)*(1+nU)/2 + p.ai*ci/p.czc) + rho*p.ghi*(1-nU)/2; };
  for (const p of pts){
    fx  += G(p, 0, d*Math.sin(b), Math.cos(b));
    let R = Math.atan2(p.sE, p.sN*n0N + p.cz*n0U); R = Math.max(-L, Math.min(L, R));
    one += G(p, Math.sin(R), Math.cos(R)*n0N, Math.cos(R)*n0U);
    two += G(p, p.sE, p.sN, p.cz);
  }
  return [fx*dt/1000, one*dt/1000, two*dt/1000];
}
const annual = arr => arr.reduce((s,v,i)=>s+v*DIAS[i],0)/365;

function compute(p){
  const lat = LAT0 + 0.1*U[N+p], lon = LON0 + 0.1*U[p];
  const rho = +document.getElementById('rho').value || 0;
  const lim = +document.getElementById('lim').value || 60;
  const axt = +document.getElementById('axt').value || 0;
  const r = {lat, lon, ghi:[], dni:[], til:[], fix:[], one:[], two:[]};
  for (let m=0;m<12;m++){
    r.ghi.push(val(p,0,m+1)/1000); r.dni.push(val(p,1,m+1)/1000); r.til.push(val(p,2,m+1)/1000);
    const [f,o,t] = dayHSP(lat, NDAY[m], val(p,0,m+1), val(p,1,m+1), rho, lim, axt);
    r.fix.push(f); r.one.push(o); r.two.push(t);
  }
  r.A = {ghi:val(p,0,0)/1000, dni:val(p,1,0)/1000, til:val(p,2,0)/1000, fix:annual(r.fix), one:annual(r.one), two:annual(r.two)};
  return r;
}

// ---------- UI ----------
const css = v => getComputedStyle(document.documentElement).getPropertyValue(v).trim();
const f2 = x => x.toFixed(2).replace('.',',');
const pct = x => (x>=0?'+':'') + (x*100).toFixed(1).replace('.',',') + '%';

function select(lat, lon){
  const p = nearest(lat, lon);
  if (p<0){
    document.getElementById('loc').textContent = `Sem dados do Atlas para ${lat.toFixed(3)}, ${lon.toFixed(3)} (fora do território brasileiro).`;
    document.getElementById('tiles').innerHTML=''; current=null; renderChart(); renderTable(); return;
  }
  current = {p, clickLat:lat, clickLon:lon};
  document.getElementById('lat').value = lat.toFixed(4);
  document.getElementById('lon').value = lon.toFixed(4);
  if (gmap){
    const pos = {lat, lng:lon};
    if (!marker) marker = new google.maps.Marker({map:gmap, position:pos}); else marker.setPosition(pos);
  }
  refresh();
}
function refresh(){
  if (!current) return;
  current.r = compute(current.p);
  const r = current.r, A = r.A;
  document.getElementById('loc').textContent =
    `Ponto clicado ${current.clickLat.toFixed(4)}, ${current.clickLon.toFixed(4)} → célula do Atlas ${r.lat.toFixed(4)}, ${r.lon.toFixed(4)}`;
  const t = (s, v, d) => `<div class="tile"><div class="k"><span class="sw" style="background:var(${s.cor})"></span>${s.nome}</div><div class="v">${f2(v)}<small>h/dia</small></div><div class="d">${d}</div></div>`;
  document.getElementById('tiles').innerHTML =
    t(SERIES[0], A.ghi, 'média anual') +
    t(SERIES[1], A.dni, 'média anual') +
    t(SERIES[2], A.til, 'média anual') +
    t(SERIES[3], A.one, `${pct(A.one/A.fix-1)} vs. fixo`) +
    t(SERIES[4], A.two, `${pct(A.two/A.fix-1)} vs. fixo`);
  renderChart(); renderTable();
}

function renderLegend(){
  const el = document.getElementById('legend');
  el.innerHTML = SERIES.map(s => `<label><input type="checkbox" data-id="${s.id}" ${visible[s.id]?'checked':''}><span class="sw" style="background:var(${s.cor})"></span>${s.nome}</label>`).join('');
  el.querySelectorAll('input').forEach(i => i.onchange = () => { visible[i.dataset.id]=i.checked; renderChart(); });
}

function renderChart(){
  const svg = document.getElementById('chart');
  if (!current || !current.r){ svg.innerHTML = `<text x="500" y="190" text-anchor="middle">Selecione um ponto no mapa para ver o gráfico</text>`; return; }
  const r = current.r, W=1000, H=380, m={l:48,r:20,t:14,b:34};
  const act = SERIES.filter(s=>visible[s.id]);
  const all = act.flatMap(s=>r[s.id]);
  const ymax = Math.max(1, Math.ceil((all.length?Math.max(...all):8)+0.5));
  const x = i => m.l + (i+0.5)*(W-m.l-m.r)/12, y = v => m.t + (1-v/ymax)*(H-m.t-m.b);
  let g = '';
  for (let v=0; v<=ymax; v++){
    g += `<line x1="${m.l}" x2="${W-m.r}" y1="${y(v)}" y2="${y(v)}" stroke="${css('--grid')}" stroke-width="1"/>`;
    g += `<text x="${m.l-8}" y="${y(v)+4}" text-anchor="end">${v}</text>`;
  }
  g += `<text x="14" y="${m.t+(H-m.t-m.b)/2}" transform="rotate(-90 14 ${m.t+(H-m.t-m.b)/2})" text-anchor="middle">HSP (h/dia)</text>`;
  MESES.forEach((mm,i)=> g += `<text x="${x(i)}" y="${H-12}" text-anchor="middle">${mm}</text>`);
  g += `<line id="xh" x1="0" x2="0" y1="${m.t}" y2="${H-m.b}" stroke="${css('--muted')}" stroke-width="1" stroke-dasharray="3 3" visibility="hidden"/>`;
  for (const s of act){
    const c = css(s.cor), d = r[s.id].map((v,i)=>`${i?'L':'M'}${x(i).toFixed(1)},${y(v).toFixed(1)}`).join('');
    g += `<path d="${d}" fill="none" stroke="${c}" stroke-width="2" stroke-linejoin="round"/>`;
    g += r[s.id].map((v,i)=>`<circle cx="${x(i)}" cy="${y(v)}" r="4" fill="${c}" stroke="${css('--surface')}" stroke-width="2"/>`).join('');
  }
  g += `<rect id="hit" x="${m.l}" y="${m.t}" width="${W-m.l-m.r}" height="${H-m.t-m.b}" fill="transparent"/>`;
  svg.innerHTML = g;
  const tip = document.getElementById('tip'), xh = svg.querySelector('#xh');
  const hit = svg.querySelector('#hit');
  hit.onmousemove = e => {
    const pt = svg.createSVGPoint(); pt.x=e.clientX; pt.y=e.clientY;
    const lp = pt.matrixTransform(svg.getScreenCTM().inverse());
    const i = Math.max(0, Math.min(11, Math.floor((lp.x-m.l)/((W-m.l-m.r)/12))));
    xh.setAttribute('x1', x(i)); xh.setAttribute('x2', x(i)); xh.setAttribute('visibility','visible');
    tip.innerHTML = `<b>${MESES[i]}</b>` + act.map(s=>`<div><span class="n"><span class="sw" style="background:var(${s.cor})"></span>${s.nome}</span><span class="x">${f2(r[s.id][i])}</span></div>`).join('');
    tip.style.display='block';
    const tw = tip.offsetWidth; let lx = e.clientX+14; if (lx+tw>innerWidth-8) lx = e.clientX-tw-14;
    tip.style.left = lx+'px'; tip.style.top = (e.clientY+14)+'px';
  };
  hit.onmouseleave = () => { tip.style.display='none'; xh.setAttribute('visibility','hidden'); };
}

function renderTable(){
  const el = document.getElementById('tableView');
  if (!current || !current.r){ el.innerHTML = '<p class="empty">Selecione um ponto.</p>'; return; }
  const r = current.r;
  const rows = [...SERIES.slice(0,3), {id:'fix', nome:'Fixo na latitude (modelo, p/ validação)'}, ...SERIES.slice(3)];
  el.innerHTML = `<table><thead><tr><th>HSP (h/dia)</th>${MESES.map(m=>`<th>${m}</th>`).join('')}<th>Anual</th></tr></thead><tbody>` +
    rows.map(s=>`<tr><td>${s.nome}</td>${r[s.id].map(v=>`<td>${f2(v)}</td>`).join('')}<td><b>${f2(r.A[s.id])}</b></td></tr>`).join('') +
    `</tbody></table>`;
}

function tab(which){
  document.getElementById('chartView').hidden = which!=='chart';
  document.getElementById('tableView').hidden = which!=='table';
  document.getElementById('tabChart').className = which==='chart'?'':'ghost';
  document.getElementById('tabTable').className = which==='table'?'':'ghost';
}

// ---------- Google Maps ----------
function loadMaps(key){
  
  window.__initMap = () => {
    gmap = new google.maps.Map(document.getElementById('map'), {
      center:{lat:-14.5, lng:-52}, zoom:4, mapTypeId:'hybrid', streetViewControl:false, fullscreenControl:true,
      restriction:{latLngBounds:{north:8, south:-37, west:-78, east:-30}, strictBounds:false}
    });
    gmap.addListener('click', e => select(e.latLng.lat(), e.latLng.lng()));
    if (current) select(current.clickLat, current.clickLon);
    document.getElementById('keybar').style.display = 'none';
  };
  window.gm_authFailure = () => { document.getElementById('map').textContent='A chave foi recusada pelo Google. Confira se a "Maps JavaScript API" está ativada e se a chave permite este endereço.'; document.getElementById('keybar').style.display=''; };
  const s = document.createElement('script');
  s.src = `https://maps.googleapis.com/maps/api/js?key=AIzaSyBZPY_TBVz0vxNxIb_KqS6U_diJBUJiTrc&callback=__initMap&language=pt-BR&region=BR`;
  s.async = true; s.onerror = () => document.getElementById('map').textContent='Não foi possível carregar o Google Maps (sem internet?). Use a consulta por coordenadas.';
  document.head.appendChild(s);
}

// ---------- init ----------
document.getElementById('go').onclick = () => select(+document.getElementById('lat').value, +document.getElementById('lon').value);
['rho','lim','axt'].forEach(id => document.getElementById(id).addEventListener('input', refresh));
document.getElementById('tabChart').onclick = () => tab('chart');
document.getElementById('tabTable').onclick = () => tab('table');
loadMaps(document.getElementById('apikey').value.trim());
matchMedia('(prefers-color-scheme: dark)').addEventListener('change', renderChart);
renderLegend();
loadData().then(() => {
  let k = ''; try { k = localStorage.getItem('gmapsKey') || ''; } catch(e){}
  const urlKey = new URLSearchParams(location.search).get('key'); if (urlKey) k = urlKey;
  document.getElementById('apikey').value = k;
  if (k) loadMaps(k); else document.getElementById('map').textContent = 'Informe a chave da API do Google Maps acima para exibir o mapa.';
  select(+document.getElementById('lat').value, +document.getElementById('lon').value);
}).catch(err => { document.getElementById('map').textContent = 'Erro ao ler os dados: ' + err.message; });
})();
