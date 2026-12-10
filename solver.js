/* Dope Lab solver — Copyright (c) 2026 Renderbrandt. All rights reserved. */
const G7=[[0,.1197],[.05,.1197],[.1,.1196],[.15,.1194],[.2,.1193],[.25,.1194],[.3,.1194],[.35,.1194],[.4,.1193],[.45,.1193],[.5,.1194],[.55,.1193],[.6,.1194],[.65,.1197],[.7,.1202],[.725,.1207],[.75,.1215],[.775,.1226],[.8,.1242],[.825,.1266],[.85,.1306],[.875,.1368],[.9,.1464],[.925,.166],[.95,.2054],[.975,.2993],[1,.3803],[1.025,.4015],[1.05,.4043],[1.075,.4034],[1.1,.4014],[1.125,.3987],[1.15,.3955],[1.2,.3884],[1.25,.381],[1.3,.3732],[1.35,.3657],[1.4,.358],[1.5,.344],[1.55,.3376],[1.6,.3315],[1.65,.326],[1.7,.3209],[1.75,.316],[1.8,.3117],[1.85,.3078],[1.9,.3042],[1.95,.301],[2,.298],[2.05,.2951],[2.1,.2922],[2.15,.2892],[2.2,.2864],[2.25,.2835],[2.3,.2807],[2.35,.2779],[2.4,.2752],[2.45,.2725],[2.5,.2697],[2.55,.267],[2.6,.2643],[2.65,.2615],[2.7,.2588],[2.75,.2561],[2.8,.2533],[2.85,.2506],[2.9,.2479],[2.95,.2451],[3,.2424],[3.1,.2368],[3.2,.2313],[3.3,.2258],[3.4,.2205],[3.5,.2154],[3.6,.2106],[3.7,.206],[3.8,.2017],[3.9,.1975],[4,.1935],[4.2,.1861],[4.4,.1793],[4.6,.173],[4.8,.1672],[5,.1618]];
const G1=[[0,.2629],[.05,.2558],[.1,.2487],[.15,.2413],[.2,.2344],[.25,.2278],[.3,.2214],[.35,.2155],[.4,.2104],[.45,.2061],[.5,.2032],[.55,.202],[.6,.2034],[.7,.2165],[.725,.223],[.75,.2313],[.775,.2417],[.8,.2546],[.825,.2706],[.85,.2901],[.875,.3136],[.9,.3415],[.925,.3734],[.95,.4084],[.975,.4448],[1,.4805],[1.025,.5136],[1.05,.5427],[1.075,.5677],[1.1,.5883],[1.125,.6053],[1.15,.6191],[1.2,.6393],[1.25,.6518],[1.3,.6589],[1.35,.6621],[1.4,.6625],[1.45,.6607],[1.5,.6573],[1.55,.6528],[1.6,.6474],[1.65,.6413],[1.7,.6347],[1.75,.628],[1.8,.621],[1.85,.6141],[1.9,.6072],[1.95,.6003],[2,.5934],[2.05,.5867],[2.1,.5804],[2.15,.5743],[2.2,.5685],[2.25,.563],[2.3,.5577],[2.35,.5527],[2.4,.5481],[2.45,.5438],[2.5,.5397],[2.6,.5325],[2.7,.5264],[2.8,.5211],[2.9,.5168],[3,.5133],[3.1,.5105],[3.2,.5084],[3.3,.5067],[3.4,.5054],[3.5,.504],[3.6,.503],[3.7,.5022],[3.8,.5016],[3.9,.501],[4,.5006],[4.2,.4998],[4.4,.4995],[4.6,.4992],[4.8,.499],[5,.4988]];
function cd(tab,m){if(m<=tab[0][0])return tab[0][1];for(let i=1;i<tab.length;i++)if(m<=tab[i][0]){const[a,b]=tab[i-1],[c,d]=tab[i];return b+(d-b)*(m-a)/(c-a)}return tab[tab.length-1][1]}
/* atmosphere: tempF, pressure inHg (station unless baro=true with altitude ft), humidity % */
function atmo(e){const Tc=(e.temp-32)*5/9,T=Tc+273.15;let P=(e.pressure||29.92)*3386.389;
  if(e.baro!==false&&e.alt)P=P*Math.pow(1-2.25577e-5*e.alt*.3048,5.25588);
  const es=611.21*Math.exp((18.678-Tc/234.5)*(Tc/(257.14+Tc))),pv=(e.humidity||0)/100*es,pd=P-pv;
  const rho=pd/(287.058*T)+pv/(461.495*T);const c=331.3*Math.sqrt(1+Tc/273.15)*(1+0.0016*(e.humidity||0)/100);return{rho,c,P}}
/* main trajectory. g: {bc,model:'G7'|'G1',mv(fps),sh(in),zero(yd),wt(gr),dia(in),len(in),twist(in),left,dragScale}
   e: conditions; s: {maxRange yd, step yd, windSpeed mph, windClock, angle deg}. returns rows */
function solve(g,e,s){const ft=.3048,yd=.9144,inch=.0254,tab=g.model==="G1"?G1:G7,A=atmo(e),bcSI=g.bc*(g.dragScale?1/g.dragScale:1)*703.0696,gr=9.80665;
  const k=v=>Math.PI/8*A.rho*cd(tab,v/A.c)/bcSI; // a = k*v^2 along -v
  const mv=g.mv*ft,sh=(g.sh||1.5)*inch,ang=(s.angle||0)*Math.PI/180;
  const wmps=(s.windSpeed||0)*.44704,wa=((s.windClock||3)%12)*Math.PI/6; // clock: 3 = from right
  const wx=-wmps*Math.cos(wa),wz=-wmps*Math.sin(wa); // headwind component along -x, crosswind blowing toward -z(left) when from right
  const fly=(elev,maxX,withWind,cb)=>{let x=0,y=-sh,z=0,vx=mv*Math.cos(elev),vy=mv*Math.sin(elev),vz=0,t=0;const dt=s.dt||.0005;
    const gx=-gr*Math.sin(ang),gy=-gr*Math.cos(ang);
    const Om=7.292115e-5,cor=withWind&&Number.isFinite(s.lat)&&Number.isFinite(s.az),la=(s.lat||0)*Math.PI/180,A=(s.az||0)*Math.PI/180,Ox=Om*Math.cos(la)*Math.cos(A),Oy=Om*Math.sin(la),Oz=-Om*Math.cos(la)*Math.sin(A);
    while(x<maxX&&t<10){const rx=vx-(withWind?wx:0),ry=vy,rz=vz-(withWind?wz:0),vr=Math.hypot(rx,ry,rz),kk=k(vr)*vr;
      let ax=-kk*rx+gx,ay=-kk*ry+gy,az=-kk*rz;if(cor){ax-=2*(Oy*vz-Oz*vy);ay-=2*(Oz*vx-Ox*vz);az-=2*(Ox*vy-Oy*vx)}const px=x;x+=vx*dt+.5*ax*dt*dt;y+=vy*dt+.5*ay*dt*dt;z+=vz*dt+.5*az*dt*dt;vx+=ax*dt;vy+=ay*dt;vz+=az*dt;t+=dt;
      if(cb)cb(px,x,y,z,vx,vy,vz,t)}return{x,y,z,t}};
  // zero: level fire, no wind, find elev so y=0 at zero range
  const zr=(g.zero||100)*yd;const gz=gx0=>{let lo=-0.01,hi=0.05;for(let i=0;i<50;i++){const m=(lo+hi)/2,r=fly(m,zr,false);if(r.y>0)hi=m;else lo=m}return(lo+hi)/2};
  const angSave=s.angle;s.angle=0;const elev0=gz();s.angle=angSave;
  // twist stability (Miller) for spin drift
  let SG=null;if(g.len&&g.dia&&g.twist&&g.wt){const tc=g.twist/g.dia,l=g.len/g.dia;SG=30*g.wt/(tc*tc*Math.pow(g.dia,3)*l*(1+l*l))*Math.cbrt(g.mv/2800)*((e.temp+460)/519)*(29.92/((A.P/3386.389)))}
  const rows=[],step=(s.step||100)*yd,max=(s.maxRange||1000)*yd;let next=s.start?s.start*yd:step;const eG=g.wt?g.wt/7000*.45359237:0;
  fly(elev0,max+1e-6,true,(px,x,y,z,vx,vy,vz,t)=>{while(next<=max+1e-6&&px<next&&x>=next){const v=Math.hypot(vx,vy,vz);let sd=0;if(SG)sd=1.25*(SG+1.2)*Math.pow(t,1.83)*inch*(g.left?-1:1);
      const dropM=y,windM=z+sd,r=next;const mil=m=>m/r*1000,moa=m=>m/r*1000*3.43775;
      rows.push({yd:Math.round(next/yd),dropIn:dropM/inch,dropMil:-mil(dropM),dropMoa:-moa(dropM),windIn:windM/inch,windMil:mil(windM),windMoa:moa(windM),spinIn:sd/inch,vel:v/ft,mach:v/A.c,energy:eG?.5*eG*v*v/1.3558179:null,tof:t});next+=step}});
  return{rows,SG,atmo:A,elev0}}
if(typeof module!=="undefined")module.exports={solve,atmo,G1,G7};
