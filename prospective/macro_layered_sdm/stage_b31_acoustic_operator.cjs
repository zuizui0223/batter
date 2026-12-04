// Reproduce with node stage_b31_acoustic_operator.cjs
function calculate(){
 const slopes=[[1.25,7.46,7.31],[10,8.90,9.34],[20,10.55,12.15],[30,12.20,13.96],[40,13.85,16.27],[50,15.50,18.58]];
 let n=0,maxerr=0;
 const check=(a,b)=>{const e=Math.abs(a-b);maxerr=Math.max(maxerr,e);if(e>1e-9)throw Error("audit discrepancy "+e);n++};
 const rows=[];
 for(const [f,ao,af] of slopes)for(const R of [5,10,20]){
  const r=Math.exp(Math.log(R)*ao/af),ratio=R/r;
  const row={f,open_R:R,forest_R:r,ratio_1:ratio,ratio_2:ratio**2,ratio_3:ratio**3};
  check(ao*Math.log(R),af*Math.log(r));
  for(let d=1;d<=3;d++)check(row["ratio_"+d],Math.exp(d*Math.log(R)*(1-ao/af)));
  // Independent root of attenuation equality using monotone bisection.
  let l=0.001,h=100;
  for(let i=0;i<80;i++){let m=(l+h)/2;if(af*Math.log(m)<ao*Math.log(R))l=m;else h=m}
  check(r,(l+h)/2);
  if((ratio>1&&!(row.ratio_3>row.ratio_2&&row.ratio_2>ratio))||(ratio<1&&!(row.ratio_3<row.ratio_2&&row.ratio_2<ratio)))throw Error("dimension ordering");n++;
  rows.push(row);
 }
 const pair=[];
 for(const R of [5,10,20])for(const d of [1,2,3]){
  const lo=rows.find(x=>x.f===20&&x.open_R===R),hi=rows.find(x=>x.f===40&&x.open_R===R);
  const v=hi["ratio_"+d]/lo["ratio_"+d];
  check(v,Math.exp(d*Math.log(R)*(10.55/12.15-13.85/16.27)));
  pair.push({open_R:R,d,ratio_40_over_20:v});
 }
 const directionality=[["open",19.7,13.85],["forest",15.7,16.27]].map(([habitat,loss,a])=>{
  const ratio=Math.exp(loss/a);
  check(a*Math.log(ratio),loss);return {habitat,loss_dB:loss,forward_back_radius_ratio:ratio,ideal_area_ratio:ratio**2,ideal_volume_ratio:ratio**3}
 });
 return {source:"10.1111/aab.70042, published Table 1 and section 3.2",rows,pair,directionality,audit:{checks:n,max_abs_error:maxerr},status:"MODEL_BASED_ACOUSTIC_GEOMETRY_ONLY_NO_K_CALIBRATION"};
}
console.log(JSON.stringify(calculate(),null,2));
