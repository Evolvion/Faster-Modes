"use strict";
// This guide runs directly from disk. main-data.js contains the computed branch.
(() => {
  const ui = id => document.getElementById(id);
  const elements = name => [...document.querySelectorAll("[data-" + name + "]")];
  const set = (id, value) => { ui(id).textContent = value; };
  const pick = (name, action) => elements(name).forEach(b =>
    b.addEventListener("click", () => action(b.dataset[name])));
  const pressed = (name, test) => elements(name).forEach(b =>
    b.setAttribute("aria-pressed", String(test(b.dataset[name]))));
  const {branch:rows, critical} = samples;
  const aqua = "#80ebd7", apricot = "#ffb581", fog = "#c5dce1", sky = "#476774";
  const ink = "#132f3d", teal = "#026e63", clay = "#ab4623", grid = "#d3deda";
  const rad = degree => degree*Math.PI/180;
  const dot = (x,y,r,fill,attr="") => '<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+fill+'" '+attr+'/>';
  const ring = (x,y,r,color,w=1,attr="") => dot(x,y,r,"none",'stroke="'+color+'" stroke-width="'+w+'" '+attr);
  const path = (d,color,w=1,attr="") => '<path d="'+d+'" stroke="'+color+'" stroke-width="'+w+'" fill="none" '+attr+'/>';
  const line = (x,y,u,v,c,w=1,attr="") => path("M"+x+" "+y+"L"+u+" "+v,c,w,attr);
  const rect = (x,y,w,h,fill) => '<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" fill="'+fill+'"/>';
  const label = (x,y,t,c=ink,anchor="middle",size=16,weight=500) =>
    '<text x="'+x+'" y="'+y+'" fill="'+c+'" text-anchor="'+anchor+
    '" font-size="'+size+'" font-weight="'+weight+'">'+t+'</text>';
  const dash = 'stroke-dasharray="5 5"';
  const axis = (lo,hi,a,b) => value => a + (value-lo)*(b-a)/(hi-lo);

  // The graph uses the actual parameter spacing, even where the samples cluster.
  function chart({idx,col,xd,yd,xt,yt,xname,tag,places,yp,fill,extra}) {
    const l=79, r=536, t=41, b=267;
    const x=axis(...xd,l,r), y=axis(...yd,b,t);
    const cx=x(rows[critical][col]), px=x(rows[idx][col]), py=y(rows[idx][3]);
    let g=fill ? rect(cx,t,r-cx,b-t,"#f7e5d9") : "";
    for(const v of yt) g+=line(l,y(v),r,y(v),grid)+label(l-11,y(v)+5,v.toFixed(yp),ink,"end",16);
    for(const v of xt) g+=line(x(v),b,x(v),b+6,ink)+label(x(v),b+26,v.toFixed(places),ink,"middle",16);
    g+=line(l,t,l,b,ink)+line(l,b,r,b,ink);
    g+=line(cx,t-10,cx,b,clay,1.8,dash);
    g+=label(cx,21,tag,clay,cx>431?"end":"middle",16,650);
    g+=label((l+r)/2,321,xname,ink,"middle",16);
    if(extra) g+=extra(x,y);
    const strip=segment=>segment.filter(d=>d[col]>=xd[0]&&d[col]<=xd[1])
      .map(d=>x(d[col])+","+y(d[3])).join(" ");
    for(const [part,color] of [[rows.slice(0,critical+1),teal],[rows.slice(critical),fill?clay:teal]]) {
      g+='<polyline points="'+strip(part)+'" fill="none" stroke="'+color+'" stroke-width="3.3" stroke-linejoin="round"/>';
    }
    g+=line(px,b,px,py,ink,1.1,'stroke-dasharray="2 5"')+
       dot(cx,y(rows[critical][3]),5,clay)+dot(px,py,8,ink,'stroke="#fff" stroke-width="3"');
    ui("curve").innerHTML=g;
    ui("curve").setAttribute("aria-label",tag+" at "+rows[critical][col].toFixed(6)+
      ". Selected "+xname+" "+rows[idx][col].toFixed(6)+", vertical value "+rows[idx][3].toFixed(8)+".");
  }
  ui("branch").max = rows.length-1;

  function drawSky(angle,edge,negative) {
    const x=243, y=121, r=101;
    const at = (theta,R=r)=>[x+R*Math.sin(rad(theta)),y-R*Math.cos(rad(theta))];
    let g=dot(x,y,r,"#13394a");
    if(edge<90) {
      for(const mid of [90,270]) {
        const half=90-edge;
        const start=at(mid-half), end=at(mid+half);
        g+='<path d="M'+[x,y]+' L'+start+' A101,101 0 0 1 '+end+'Z" fill="#9c492a"/>';
        for(const p of [start,end])g+=line(x,y,...p,apricot,1.3,dash);
      }
    }
    g+=ring(x,y,r,fog,1.3)+line(x,7,x,235,sky,1.4,dash)+line(20,y,467,y,sky,1.4,dash);
    for(let i=0;i<36;i++)g+=line(...at(i*10,102),...at(i*10,i%3?105:109),fog,i%3?.8:1.6);
    g+=line(126,21,222,21,fog)+label(118,26,"Radial",fog,"end",17)+
       label(486,y-13,"Tangent",fog,"end",17);
    g+=line(...at(angle+180),...at(angle),aqua,2.7)+dot(...at(angle+180),4.3,aqua)+
       dot(x,y,4.7,"#fff")+dot(...at(angle),11,aqua,'opacity=".2"')+dot(...at(angle),6.2,"#fff",'stroke="'+aqua+'" stroke-width="2.5"');
    if(angle>0)g+=path("M"+at(0,39)+" A39,39 0 0 1 "+at(angle,39),aqua,2);
    g+=label(484,29,"θ = "+angle+"°",aqua,"end",21,600);
    if(edge<90){
      g+=rect(15,192,15,15,"#c66336")+label(41,206,"w− < 0",apricot,"start",17,600);
      g+=label(484,201,"Band edge",apricot,"end",16)+label(484,223,edge.toFixed(2)+"°",fog,"end",18,600);
    }else{
      g+=label(17,207,edge===90?"Zero at 90°":"No negative",fog,"start",16);
      if(edge>90)g+=label(17,228,"sector",fog,"start",16);
    }
    ui("directions").innerHTML=g;
    ui("directions").setAttribute("aria-label","Meridional section. The selected normal is "+angle+
      " degrees from radial. "+(negative?"Its slow squared speed is negative. ":"")+
      (edge<90?"The negative region starts beyond "+edge.toFixed(2)+" degrees.":"No negative region."));
  }

  function horizon(){
    const c=+ui("parameter").value/100, theta=+ui("angle").value;
    const g=Math.sqrt((c-1)/(24*c*c)), z=theta===90?0:Math.cos(rad(theta))**2;
    const denom=3*c-1+Math.sqrt((c-1)*(c+23));
    // Rationalize the slow root to avoid cancellation at c = 3/2.
    const xm=2*c*(3-2*c)/denom, xp=c*denom/(2*(2-c));
    const w=x=>z+(1-z)*x, slow=w(xm);
    const edge=xm>0?Infinity:Math.acos(Math.sqrt(-xm/(1-xm)))*180/Math.PI;
    const fmt=v=>Math.abs(v)>99?v.toFixed(3):v.toFixed(5).replace("-","−");
    set("slow",fmt(slow));set("pure",fmt(w(c)));set("fast",fmt(w(xp)));
    set("angleText",theta+"°");set("cText",c.toFixed(2));set("z",z.toFixed(6));
    ui("angle").setAttribute("aria-valuetext",theta+" degrees");
    ui("parameter").setAttribute("aria-valuetext",c.toFixed(2));
    set("gamma",c===1.5?"1/√108":g.toFixed(8));set("kinetic",((2-c)/c).toFixed(6));
    set("regime",c<1.5?"Below threshold":c>1.5?"Above threshold":"At threshold");
    pressed("c",k=>+k===+ui("parameter").value);
    pressed("angle",k=>+k===theta);
    if(!theta){
      set("diagnosis","Three unit limits");
      set("why","All radial squared speeds approach one in this frame. For the linear family a faster mode still exists at each finite exterior radius.");
    } else if(slow<0){
      set("diagnosis","An imaginary pair and a faster mode");
      set("why","The slow squared speed is negative for this direction. The pure and fast roots are real and above one. The kinetic factor stays positive.");
    } else if(slow===0){
      set("diagnosis","The slow root vanishes");
      set("why","Exactly at the threshold the tangent is marginal in the horizon limit. For linear coupling its squared speed becomes positive immediately outside.");
    } else {
      set("diagnosis","Three positive squared speeds");
      set("why",c>1.5?"This direction misses the negative band. More tangential directions have an imaginary pair.":
        "The chosen direction has a slower mode and two modes faster than light in the horizon limit.");
    }
    set("band",c>1.5?"In the first quadrant the slow root is negative for θ above approximately "+
      edge.toFixed(2)+"°. Reflection gives the second half of the band.":c===1.5?
      "Only the tangential limit reaches zero. No negative sector is present.":"The slow squared speed is positive in every direction in this limit.");
    drawSky(theta,edge,slow<0);
  }
  for(const id of ["parameter","angle"]) ui(id).addEventListener("input",horizon);
  pick("angle",k=>{ui("angle").value=k;horizon();});
  pick("c",k=>{ui("parameter").value=k;horizon();});
  horizon();

  const marks={critical,turn:samples.turn,last:rows.length-1};
  function showMass(i) {
    const [p,c,,m,edge]=rows[i], onset=i===critical, minimum=i===samples.turn;
    ui("branch").value=i;
    ui("branch").setAttribute("aria-valuetext","c equals "+c.toFixed(6));
    set("p",onset?"1/3":p.toFixed(7));set("valueC",c.toFixed(6));set("mass",m.toFixed(9));
    set("edge",edge===null?(onset?"1 (horizon limit)":"—"):edge.toFixed(8));
    set("massFlag",onset?"Angular onset":minimum?"Local minimum":i<critical?"Below onset":i<samples.turn?"Before the minimum":"Past the minimum");
    set("massTitle",onset?"The tangent reaches zero":minimum?"The mass turns upwards":i<critical?"Positive horizon limit":"A negative tangential limit");
    pressed("mass",name=>marks[name]===i);
    chart({idx:i,col:1,xd:[1.42,2.007],yd:[1.2025,1.20515],xt:[1.45,1.55,1.65,1.75,1.85,1.95],
      yt:[1.2025,1.203,1.2035,1.204,1.2045,1.205],xname:"Horizon parameter c",tag:"Onset",places:2,yp:4,fill:false,
      extra:(x,y)=>{
        const u=x(rows[samples.turn][1]), v=y(rows[samples.turn][3]);
        return line(u,145,u,v,teal,1.7,dash)+label(u,135,"Minimum",teal,"middle",17,650)+dot(u,v,6,teal);
      }});
  }
  ui("branch").addEventListener("input",e=>showMass(+e.target.value));
  pick("mass",k=>showMass(marks[k]));showMass(critical);

  // Prescribe the intersections of the two affine factors with the unit circle.
  // Empty groups use the line at infinity, which has no affine trace.
  const svg=ui("conic"), cx=240,cy=176,R=129, start=[24,147,94,283];
  let angles=start.slice(), n=4, current=0, drag=null;
  const point=(a,r=R)=>[cx+r*Math.cos(rad(a)),cy-r*Math.sin(rad(a))];
  const distance=(a,b)=>Math.min(Math.abs(a-b),360-Math.abs(a-b));
  function free(a,i){
    for(let d=0;d<=180;d++){
      for(const sign of [1,-1]){
        const v=(a+sign*d+360)%360;
        if(angles.slice(0,n).every((b,j)=>j===i||distance(v,b)>=12))return v;
      }
    }
    return angles[i];
  }
  function factor(group,color) {
    if(!group.length)return "";
    const [x,y]=point(group[0]);
    const [dx,dy]=group.length===1?[y-cy,cx-x]:point(group[1]).map((v,i)=>v-[x,y][i]);
    const k=570/Math.hypot(dx,dy);
    return line(x-k*dx,y-k*dy,x+k*dx,y+k*dy,color,2.4);
  }
  function drawPoints(){
    const a=angles.slice(0,n), group1=a.slice(0,2), group2=a.slice(2);
    let g='<defs><clipPath id="frame"><rect x="15" y="12" width="450" height="330" rx="8"/></clipPath></defs>';
    g+=line(32,cy,447,cy,sky,1,dash)+line(cx,8,cx,343,sky,1,dash);
    g+=ring(cx,cy,R,fog,2.1)+dot(cx,cy,3,fog);
    for(let d=0;d<360;d+=15)g+=line(...point(d,R-1),...point(d,R+5),sky,1);
    g+='<g clip-path="url(#frame)">'+factor(group1,aqua)+factor(group2,apricot)+'</g>';
    a.forEach((v,i)=>{
      const [x,y]=point(v), color=i<2?aqua:apricot;
      if(i===current)g+=ring(x,y,13,"white",1.7);
      g+=dot(x,y,7.5,color,'stroke="#102b37" stroke-width="2"');
      g+=label(...point(v,R+25).map((w,j)=>j?w+6:w), "ABCD"[i],color,"middle",17,650);
      g+=dot(x,y,14,"transparent",'class="handle" data-handle="'+i+'"');
    });
    svg.innerHTML=g;
    svg.setAttribute("aria-label","Exceptional points on the transverse circle. "+
      (n?a.map((d,i)=>"ABCD"[i]+" at "+d+" degrees").join(", "):"No intersections."));
    set("countLabel",n+" exception"+(n===1?"":"s"));
    ui("position").value=angles[current];
    ui("position").setAttribute("aria-valuetext",angles[current]+" degrees");
    set("angleNow",angles[current]+"°");
    const forms=["the line at infinity","a tangent","a chord"];
    const description=group1.length===group2.length
      ?["Both factors use the line at infinity.","Both lines are tangents.","Both lines are chords."][group1.length]
      :"The first line is "+forms[group1.length]+" and the second is "+forms[group2.length]+".";
    set("factors",description+" "+(n?"The product vanishes at "+a.map((v,i)=>"ABCD"[i]+" ("+v+"°)").join(", ")+".":"There is no zero on the circle."));
  }
  function selectCount(count) {
    n=count;
    current=Math.min(current,Math.max(0,n-1));
    for(let i=0;i<n;i++)angles[i]=free(angles[i],i);
    ui("pointTools").hidden=!n;
    ui("selected").replaceChildren(...angles.slice(0,n).map((a,i)=>new Option("Point "+"ABCD"[i],i)));
    ui("selected").value=current;
    pressed("count",k=>+k===n);
    drawPoints();
  }
  function move(a){
    angles[current]=free((Math.round(a)+360)%360,current);
    drawPoints();
  }
  pick("count",k=>selectCount(+k));
  ui("selected").addEventListener("change",e=>{current=+e.target.value;drawPoints();});
  ui("position").addEventListener("input",e=>move(+e.target.value));
  ui("position").addEventListener("keydown",e=>{
    const step={ArrowLeft:-1,ArrowDown:-1,ArrowRight:1,ArrowUp:1}[e.key];
    if(!step)return;
    e.preventDefault();
    for(let d=1;d<360;d++){
      const target=(angles[current]+step*d+360)%360;
      if(free(target,current)===target){move(target);return;}
    }
  });
  ui("reset").addEventListener("click",()=>{angles=start.slice();current=0;selectCount(4);});
  svg.addEventListener("pointerdown",e=>{
    if(!e.target.hasAttribute("data-handle")||drag!==null)return;
    e.preventDefault();
    current=+e.target.dataset.handle;
    ui("selected").value=current;
    drag=e.pointerId;
    svg.setPointerCapture(drag);
    drawPoints();
  });
  svg.addEventListener("pointermove",e=>{
    if(e.pointerId!==drag)return;
    const p=new DOMPoint(e.clientX,e.clientY).matrixTransform(svg.getScreenCTM().inverse());
    if(Math.hypot(p.x-cx,p.y-cy)>10)move(Math.atan2(cy-p.y,p.x-cx)*180/Math.PI);
  });
  for(const name of ["pointerup","pointercancel","lostpointercapture"])
    svg.addEventListener(name,e=>{if(e.pointerId===drag)drag=null;});
  selectCount(4);
})();
