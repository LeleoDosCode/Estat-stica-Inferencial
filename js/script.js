var tipo='zm';
 
function setTipo(el,v){
  document.querySelectorAll('.radio-item').forEach(function(r){r.classList.remove('on');});
  el.classList.add('on'); tipo=v;
  document.getElementById('f-zm').style.display=v==='zm'?'':'none';
  document.getElementById('f-tm').style.display=v==='tm'?'':'none';
  document.getElementById('f-zp').style.display=v==='zp'?'':'none';
  var d={zm:'Estatística Z para média com σ populacional conhecido ou n ≥ 30.',
         tm:'Estatística T para média com σ desconhecido e n < 30 · gl = n − 1.',
         zp:'Estatística Z para proporção amostral p̂.'};
  document.getElementById('ddesc').textContent=d[v];
}
 
function npdf(x){return Math.exp(-0.5*x*x)/Math.sqrt(2*Math.PI);}
function ncdf(x){
  // Implementacao via funcao de erro (erf) — serie de Taylor
  // erf(x) = (2/sqrt(pi)) * integral_0^x e^(-t^2) dt
  function erf(z){
    // Aproximacao de Chebyshev — erro < 1.2e-7
    var t = 1.0/(1.0+0.5*Math.abs(z));
    var tau = t*Math.exp(-z*z-1.26551223
      +t*(1.00002368
      +t*(0.37409196
      +t*(0.09678418
      +t*(-0.18628806
      +t*(0.27886807
      +t*(-1.13520398
      +t*(1.48851587
      +t*(-0.82215223
      +t*0.17087294)))))))));
    return z>=0 ? 1.0-tau : tau-1.0;
  }
  return 0.5*(1.0+erf(x/Math.sqrt(2)));
}
function lgam(x){
  var c=[76.18009172947146,-86.50532032941677,24.01409824083091,-1.231739572450155,1.208650973866179e-3,-5.395239384953e-6];
  var y=x,tmp=x+5.5;tmp-=(x+0.5)*Math.log(tmp);var ser=1.000000000190015;
  for(var j=0;j<6;j++){y+=1;ser+=c[j]/y;}return -tmp+Math.log(2.5066282746310005*ser/x);
}
function bcf(x,a,b){
  var MAXIT=200,EPS=3e-7,qab=a+b,qap=a+1,qam=a-1,c=1,d=1-qab*x/qap;
  if(Math.abs(d)<1e-30)d=1e-30;d=1/d;var h=d;
  for(var m=1;m<=MAXIT;m++){
    var m2=2*m,aa=m*(b-m)*x/((qam+m2)*(a+m2));
    d=1+aa*d;if(Math.abs(d)<1e-30)d=1e-30;c=1+aa/c;if(Math.abs(c)<1e-30)c=1e-30;d=1/d;h*=d*c;
    aa=-(a+m)*(qab+m)*x/((a+m2)*(qap+m2));
    d=1+aa*d;if(Math.abs(d)<1e-30)d=1e-30;c=1+aa/c;if(Math.abs(c)<1e-30)c=1e-30;d=1/d;var del=d*c;h*=del;
    if(Math.abs(del-1)<EPS)break;
  }return h;
}
function ibeta(x,a,b){
  if(x<=0)return 0;if(x>=1)return 1;
  var lb=lgam(a)+lgam(b)-lgam(a+b);
  return Math.exp(Math.log(x)*a+Math.log(1-x)*b-lb)/a*bcf(x,a,b);
}
function tcdf(t,df){
  if(df>=120)return ncdf(t);
  var x=df/(df+t*t),p=0.5*ibeta(x,df/2,0.5);return t<0?p:1-p;
}
function pval(stat,cauda,df){
  var cdf=df!=null?function(x){return tcdf(x,df);}:ncdf;
  var p;
  if(cauda==='bilateral')p=2*(1-cdf(Math.abs(stat)));
  else if(cauda==='esquerda')p=cdf(stat);
  else p=1-cdf(stat);
  return Math.max(1e-15,Math.min(1,p));
}
function zinv(p){
  var lo=-8,hi=8;
  for(var i=0;i<120;i++){var m=(lo+hi)/2;if(ncdf(m)<p)lo=m;else hi=m;}return(lo+hi)/2;
}
function zcrit(alpha,cauda){
  if(cauda==='bilateral')return Math.abs(zinv(1-alpha/2));
  if(cauda==='direita')  return Math.abs(zinv(1-alpha));
  return Math.abs(zinv(alpha));
}
function f4(v){return v.toFixed(4);}
function f6(v){return v.toFixed(6);}
function cs(c){return c==='bilateral'?'≠':c==='esquerda'?'<':'>';}
 
function run(){
  var h0=parseFloat(document.getElementById('h0').value);
  var cauda=document.getElementById('cauda').value;
  var alpha=parseFloat(document.getElementById('alpha').value);
  if(isNaN(h0)){alert('Informe o valor de H₀.');return;}
 
  var stat,df=null,lbl,steps=[];
 
  if(tipo==='zm'){
    var xb=parseFloat(document.getElementById('xb').value);
    var sg=parseFloat(document.getElementById('sig').value);
    var n=parseInt(document.getElementById('nz').value);
    if(isNaN(xb)||isNaN(sg)||isNaN(n)||n<1){alert('Preencha x̄, σ e n.');return;}
    var se=sg/Math.sqrt(n);stat=(xb-h0)/se;lbl='Z';
    steps=sZM(xb,h0,sg,n,se,stat,cauda,alpha);
  }else if(tipo==='tm'){
    var xb=parseFloat(document.getElementById('xbt').value);
    var s=parseFloat(document.getElementById('st').value);
    var n=parseInt(document.getElementById('nt').value);
    if(isNaN(xb)||isNaN(s)||isNaN(n)||n<2){alert('Preencha x̄, s e n.');return;}
    df=n-1;var se=s/Math.sqrt(n);stat=(xb-h0)/se;lbl='T';
    steps=sT(xb,h0,s,n,df,se,stat,cauda,alpha);
  }else{
    var ph=parseFloat(document.getElementById('ph').value);
    var n=parseInt(document.getElementById('np').value);
    if(isNaN(ph)||isNaN(n)||n<1||ph<0||ph>1){alert('Preencha p̂ e n.');return;}
    var p0=h0,q0=1-p0,se=Math.sqrt(p0*q0/n);stat=(ph-p0)/se;lbl='Z';
    steps=sZP(ph,p0,n,se,stat,cauda,alpha);
  }
 
  var pv=pval(stat,cauda,df);
  var rej=pv<alpha;
 
  var vd=document.getElementById('verd');
  vd.className='verdict '+(rej?'rej':'acc');
  document.getElementById('vtitle').textContent=rej?'Rejeitar H₀':'Não Rejeitar H₀';
  document.getElementById('vdesc').textContent=rej
    ?'P-Valor = '+f6(pv)+' < α = '+alpha+' → Evidência estatística suficiente para rejeitar H₀. Aceita-se H₁.'
    :'P-Valor = '+f6(pv)+' ≥ α = '+alpha+' → Evidência insuficiente para rejeitar H₀. H₀ não pode ser descartada.';
 
  var gl=df!=null?'<div class="met"><div class="mlbl">Graus de Lib.</div><div class="mval blue">'+df+'</div></div>':'';
  document.getElementById('mets').innerHTML=
    '<div class="met"><div class="mlbl">Estatística '+lbl+'</div><div class="mval '+(rej?'red':'green')+'">'+f4(stat)+'</div></div>'+
    '<div class="met"><div class="mlbl">P-Valor</div><div class="mval '+(rej?'red':'green')+'">'+f6(pv)+'</div></div>'+
    '<div class="met"><div class="mlbl">Nível α</div><div class="mval blue">'+alpha+'</div></div>'+
    '<div class="met"><div class="mlbl">Cauda</div><div class="mval sm">'+cauda+'</div></div>'+
    gl;
 
  drawCurve(stat,cauda,alpha,lbl);
 
  document.getElementById('sb').innerHTML=steps.map(function(s,i){
    return '<div class="srow"><div class="snum">'+(i+1)+'</div><div class="sbod">'+
      '<div class="sttl">'+s.t+'</div>'+
      (s.m?'<code class="smath">'+s.m+'</code>':'')+
      (s.n?'<div class="snote">'+s.n+'</div>':'')+
      '</div></div>';
  }).join('');
 
  var rw=document.getElementById('rw');
  rw.classList.add('show');
  setTimeout(function(){rw.scrollIntoView({behavior:'smooth',block:'start'});},60);
}
 
function sZM(xb,h0,sg,n,se,stat,cauda,alpha){
  var pv=pval(stat,cauda,null),rej=pv<alpha;
  return [
    {t:'Estabelecer as hipóteses',m:'H₀: μ = '+h0+'\nH₁: μ '+cs(cauda)+' '+h0,n:'Teste '+cauda+'.'},
    {t:'Calcular o Erro Padrão da Média',m:'SE = σ / √n\n   = '+sg+' / √'+n+'\n   = '+sg+' / '+f4(Math.sqrt(n))+'\n   = '+f4(se)},
    {t:'Calcular a Estatística Z',m:'Z = (x̄ − μ₀) / SE\n  = ('+xb+' − '+h0+') / '+f4(se)+'\n  = '+f4(xb-h0)+' / '+f4(se)+'\n  = '+f4(stat)},
    {t:'Calcular o P-Valor',m:cauda==='bilateral'
      ?'P-Valor = 2 · P(Z > |'+f4(stat)+'|)\n       = 2 · [1 − Φ('+f4(Math.abs(stat))+')]\n       = '+f6(pv)
      :cauda==='esquerda'
      ?'P-Valor = P(Z < '+f4(stat)+') = Φ('+f4(stat)+') = '+f6(pv)
      :'P-Valor = P(Z > '+f4(stat)+') = 1 − Φ('+f4(stat)+') = '+f6(pv)},
    {t:'Comparar P-Valor com α e decidir',m:'P-Valor = '+f6(pv)+'   ×   α = '+alpha,
     n:rej?'P-Valor < α → REJEITAR H₀. Existe evidência estatística para aceitar H₁.':'P-Valor ≥ α → NÃO REJEITAR H₀. Sem evidência suficiente contra H₀.'}
  ];
}
function sT(xb,h0,s,n,df,se,stat,cauda,alpha){
  var pv=pval(stat,cauda,df),rej=pv<alpha;
  return [
    {t:'Estabelecer as hipóteses',m:'H₀: μ = '+h0+'\nH₁: μ '+cs(cauda)+' '+h0,n:'Teste T — σ desconhecido, n < 30.'},
    {t:'Graus de liberdade',m:'gl = n − 1 = '+n+' − 1 = '+df},
    {t:'Calcular o Erro Padrão Amostral',m:'SE = s / √n\n   = '+s+' / √'+n+'\n   = '+f4(se)},
    {t:'Calcular a Estatística T',m:'T = (x̄ − μ₀) / SE\n  = ('+xb+' − '+h0+') / '+f4(se)+'\n  = '+f4(stat)},
    {t:'Calcular o P-Valor (t, gl = '+df+')',m:cauda==='bilateral'
      ?'P-Valor = 2 · P(T > |'+f4(stat)+'|, gl='+df+') = '+f6(pv)
      :cauda==='esquerda'
      ?'P-Valor = P(T < '+f4(stat)+', gl='+df+') = '+f6(pv)
      :'P-Valor = P(T > '+f4(stat)+', gl='+df+') = '+f6(pv)},
    {t:'Comparar P-Valor com α e decidir',m:'P-Valor = '+f6(pv)+'   ×   α = '+alpha,
     n:rej?'P-Valor < α → REJEITAR H₀.':'P-Valor ≥ α → NÃO REJEITAR H₀.'}
  ];
}
function sZP(ph,p0,n,se,stat,cauda,alpha){
  var q0=1-p0,pv=pval(stat,cauda,null),rej=pv<alpha;
  return [
    {t:'Estabelecer as hipóteses',m:'H₀: p = '+p0+'\nH₁: p '+cs(cauda)+' '+p0},
    {t:'Calcular o desvio padrão sob H₀',m:'SE = √(p₀ · q₀ / n)\n   = √('+p0+' × '+f4(q0)+' / '+n+')\n   = √'+f6(p0*q0/n)+'\n   = '+f4(se)},
    {t:'Calcular a Estatística Z',m:'Z = (p̂ − p₀) / SE\n  = ('+ph+' − '+p0+') / '+f4(se)+'\n  = '+f4(stat)},
    {t:'Calcular o P-Valor',m:cauda==='bilateral'
      ?'P-Valor = 2 · P(Z > |'+f4(stat)+'|) = '+f6(pv)
      :cauda==='esquerda'
      ?'P-Valor = P(Z < '+f4(stat)+') = '+f6(pv)
      :'P-Valor = P(Z > '+f4(stat)+') = '+f6(pv)},
    {t:'Comparar P-Valor com α e decidir',m:'P-Valor = '+f6(pv)+'   ×   α = '+alpha,
     n:rej?'P-Valor < α → REJEITAR H₀.':'P-Valor ≥ α → NÃO REJEITAR H₀.'}
  ];
}
 
function drawCurve(stat,cauda,alpha,lbl){
  var W=620,H=190,pL=44,pR=20,pT=28,pB=32;
  var cW=W-pL-pR,cH=H-pT-pB,xMn=-4.2,xMx=4.2,mx=npdf(0);
  function mx_(x){return pL+(x-xMn)/(xMx-xMn)*cW;}
  function my_(y){return pT+cH-(y/mx)*cH;}
  var curve='';
  for(var i=0;i<=400;i++){var x=xMn+(xMx-xMn)*i/400;curve+=(i===0?'M':'L')+mx_(x).toFixed(1)+','+my_(npdf(x)).toFixed(1)+' ';}
  function area(a,b){
    a=Math.max(xMn,a);b=Math.min(xMx,b);
    var d='M'+mx_(a).toFixed(1)+','+my_(0).toFixed(1)+' ';
    for(var i=0;i<=80;i++){var x=a+(b-a)*i/80;d+='L'+mx_(x).toFixed(1)+','+my_(npdf(x)).toFixed(1)+' ';}
    return d+'L'+mx_(b).toFixed(1)+','+my_(0).toFixed(1)+'Z';
  }
  var zc=zcrit(alpha,cauda),reg='';
  if(cauda==='bilateral'){reg='<path d="'+area(xMn,-zc)+'" fill="rgba(239,68,68,.28)"/><path d="'+area(zc,xMx)+'" fill="rgba(239,68,68,.28)"/>';}
  else if(cauda==='esquerda'){reg='<path d="'+area(xMn,-zc)+'" fill="rgba(239,68,68,.28)"/>';}
  else{reg='<path d="'+area(zc,xMx)+'" fill="rgba(239,68,68,.28)"/>';}
  var sx=Math.max(xMn+.1,Math.min(xMx-.1,stat));
  var sline='<line x1="'+mx_(sx).toFixed(1)+'" y1="'+(pT-4)+'" x2="'+mx_(sx).toFixed(1)+'" y2="'+my_(0)+'" stroke="#1a7abf" stroke-width="2" stroke-dasharray="5,3"/>'
    +'<text x="'+mx_(sx).toFixed(1)+'" y="'+(pT-9)+'" text-anchor="middle" fill="#1a7abf" font-family="Ubuntu Mono" font-size="11" font-weight="700">'+lbl+'='+stat.toFixed(2)+'</text>';
  var axis='<line x1="'+pL+'" y1="'+my_(0)+'" x2="'+(pL+cW)+'" y2="'+my_(0)+'" stroke="rgba(26,122,191,.25)" stroke-width="1"/>';
  [-3,-2,-1,0,1,2,3].forEach(function(v){axis+='<text x="'+mx_(v).toFixed(1)+'" y="'+(H-4)+'" text-anchor="middle" fill="#6899bb" font-family="Ubuntu Mono" font-size="10">'+v+'</text>';});
  document.getElementById('curv').innerHTML='<svg viewBox="0 0 '+W+' '+H+'" xmlns="http://www.w3.org/2000/svg" style="width:100%;max-height:190px;">'+reg+'<path d="'+curve+'" fill="none" stroke="#2596d4" stroke-width="2"/>'+sline+axis+'<text x="'+(pL+cW/2)+'" y="'+H+'" text-anchor="middle" fill="#6899bb" font-family="Ubuntu Mono" font-size="10">Estatística '+lbl+'</text></svg>';
}
 
function tog(btn){
  var b=document.getElementById('sb');
  if(b.classList.contains('open')){b.classList.remove('open');btn.textContent='▶ Ver resolução passo a passo';}
  else{b.classList.add('open');btn.textContent='▼ Ocultar resolução';}
}
function clear_(){
  document.getElementById('rw').classList.remove('show');
  document.querySelectorAll('input[type=number]').forEach(function(i){i.value='';});
}