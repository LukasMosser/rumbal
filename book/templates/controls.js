const series=%%TIME%%, gas=%%GAS%%, byId=id=>document.getElementById(id);
function marker(id,x,values,min,max){
 const svg=byId(id);
 svg.replaceChildren();
 const add=(kind,props)=>{const e=document.createElementNS(svg.namespaceURI,kind);for (let p in props)e.setAttribute(p,props[p]);svg.appendChild(e)};
 add('line',{x1:x,x2:x,y1:25.2,y2:140.2,stroke:'#243735','stroke-width':.8,'stroke-dasharray':'2 2'});
 values.forEach((v,i)=>add('circle',{cx:x,cy:140.2-115*(v-min)/(max-min),r:i?2.8:4,stroke:'#fff','stroke-width':.75,fill:i?'#DD180E':'#2255EC'}))
}
function withdrawal(){
 const t=Number(byId('taken').value),p=gas[2*t],ideal=20-t*.2;
 byId('taken-label').textContent=t.toFixed(1)+' million Sm³';
 byId('gas-values').innerHTML='<span>Tabulated Z &nbsp;<b>'+p.toFixed(3)+' MPa</b></span><span>Ideal gas &nbsp;<b>'+ideal.toFixed(3)+' MPa</b></span>';
 marker('gas-plot',37+t*204/70,[p,ideal],4.5,21)
}
function day(){
 const k=Number(byId('day').value)-1,a=series[0][k],b=series[1][k],x=37+(k+.25)*204/7.5;
 byId('day-label').textContent='Day '+(k+1)+' of 8';
 byId('oil-values').innerHTML=['Separator (MPa)','P1 bottom-hole (MPa)','Field oil (Sm³/day)','Oil to date (Sm³)'].map((s,i)=>'<tr><td>'+s+'</td><td>'+a[i].toFixed(i?3:1)+'</td><td>'+b[i].toFixed(i?3:1)+'</td></tr>').join('');
 byId('difference').innerHTML='Additional oil to date at constant 3 MPa &nbsp; '+(b[3]-a[3]).toFixed(3)+' Sm³';
 marker('production-plot',x,[a[2],b[2]],60,79);marker('additional-plot',x+1,[b[3]-a[3]],-.95,34)
}

byId('day').addEventListener('input',day);byId('taken').addEventListener('input',withdrawal);
day();withdrawal();
const eqs=[...document.querySelectorAll('.eq')].map(e=>[e,e.querySelector('.formula')]);
function fit(){
  for(const [e,f] of eqs){e.classList.remove('wrap');f.style.fontSize=''}
  const need=eqs.filter(([e,f])=>f.scrollWidth>f.clientWidth+1);
  for (const [e] of need)e.classList.add('wrap');
  const widths=need.map(([e,f])=>[f,f.clientWidth/f.scrollWidth]);
  for(const [f,factor] of widths)if(factor<1)f.style.fontSize=Math.max(.72,factor-.023)+'em';
}
function back(){byId('back').hidden=byId('abstract').getBoundingClientRect().top>150}
let raf;window.addEventListener('resize',()=>{cancelAnimationFrame(raf);raf=requestAnimationFrame(fit)});window.addEventListener('scroll',back,{passive:true});document.fonts.ready.then(()=>{fit();back()});back()
