/* Dope Lab learning model — Copyright (c) 2026 Renderbrandt. All rights reserved. */
/* Velocity: weighted linear fit of chrono averages vs temperature. */
function fitVelocity(p,vel){const pts=vel.filter(v=>Number.isFinite(v.avg)&&Number.isFinite(v.temp)).map(v=>({x:v.temp,y:v.avg,w:Math.max(1,v.n||5)}));
  const base={mvAt:t=>p.mv+(p.sens||0)*(t-(p.mvTemp??59)),src:"profile",sens:p.sens||0,n:0};
  if(!pts.length)return base;const W=pts.reduce((a,q)=>a+q.w,0),mx=pts.reduce((a,q)=>a+q.w*q.x,0)/W,my=pts.reduce((a,q)=>a+q.w*q.y,0)/W;
  const span=Math.max(...pts.map(q=>q.x))-Math.min(...pts.map(q=>q.x));let b=p.sens||0,learned=false;
  if(pts.length>=2&&span>=15){const sxx=pts.reduce((a,q)=>a+q.w*(q.x-mx)**2,0);b=pts.reduce((a,q)=>a+q.w*(q.x-mx)*(q.y-my),0)/sxx;b=Math.max(-4,Math.min(4,b));learned=true}
  const shots=pts.reduce((a,q)=>a+q.w,0);return{mvAt:t=>my+b*(t-mx),src:"chrono",sens:b,learnedSens:learned,n:pts.length,shots,meanT:mx,span}}
/* Predicted elevation (mil, positive = up) for one observation */
function predict(p,mv,ds,o){const e=o.env||{};const r=solve({...p,mv,dragScale:ds},{temp:e.temp??59,pressure:e.pressure??29.92,baro:e.baro!==false,alt:e.alt||0,humidity:e.humidity??0},{maxRange:o.yd,start:o.yd,step:o.yd,angle:e.angle||0,lat:e.lat??undefined,az:e.az??undefined,dt:.001});
  return r.rows.length?r.rows[0].dropMil:null}
function golden(f,a,b,it){const g=(Math.sqrt(5)-1)/2;let c=b-g*(b-a),d=a+g*(b-a),fc=f(c),fd=f(d);for(let i=0;i<it;i++){if(fc<fd){b=d;d=c;fd=fc;c=b-g*(b-a);fc=f(c)}else{a=c;c=d;fc=fd;d=a+g*(b-a);fd=f(d)}}return(a+b)/2}
/* Fit drag scale (and MV when no chrono data) to observed impacts */
function fitImpacts(p,vm,hits){const obs=hits.filter(h=>h.yd>=150&&Number.isFinite(h.mil)).map(h=>({...h,w:Math.max(1,h.shots||1)*Math.min(1,h.yd/600)}));
  const mvFor=o=>vm.mvAt(o.env&&o.env.temp!=null?o.env.temp:59);let mvAdj=0,ds=1;
  if(!obs.length)return{ds:1,mvAdj:0,n:0,rms:null,res:[]};
  const sse=(d,m)=>obs.reduce((a,o)=>{const pr=predict(p,mvFor(o)+m,d,o);return a+o.w*(pr-o.mil)**2},0);
  const far=obs.filter(o=>o.yd>=500),near=obs.filter(o=>o.yd<500);const fitMv=vm.src!=="chrono"&&far.length&&near.length&&new Set(obs.map(o=>o.yd)).size>=2;
  if(far.length||obs.length===1||!fitMv){ds=golden(d=>sse(d,0),.75,1.35,22)}
  if(fitMv){for(let k=0;k<3;k++){mvAdj=golden(m=>sse(ds,m),-200,200,20);ds=golden(d=>sse(d,mvAdj),.75,1.35,20)}}
  const res=obs.map(o=>{const pr=predict(p,mvFor(o)+mvAdj,ds,o),pb=predict(p,mvFor(o),1,o);return{id:o.id,yd:o.yd,obs:o.mil,pred:pr,book:pb,err:pr-o.mil}});
  const rms=Math.sqrt(res.reduce((a,r)=>a+r.err**2,0)/res.length);return{ds,mvAdj,n:obs.length,rms,res,fitMv,maxYd:Math.max(...obs.map(o=>o.yd))}}
if(typeof module!=="undefined")module.exports={fitVelocity,fitImpacts,predict};
