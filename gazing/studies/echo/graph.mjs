// Center first in the algebraic expression. No wrap from end to start.
export function graph(signal,a,n,lag=22){
  let numerator=0,denominator=0;
  for (const v of signal){
    let all=0,sq=0,g=0;
    for (let j=0;j<lag;j++){
      let sum=0,count=0;
      for(let p=a+j;p<a+n;p+=lag){const y=v[p];sum+=y;sq+=y*y;count++;}
      all+=sum;g+=sum*sum/count;
    }
    const dc=all*all/n;
    numerator+=g-dc;denominator+=sq-dc;
  }
  return denominator>1e-15 ? Math.max(0,Math.min(1,numerator/denominator)) : 0;
}
// Extra 22-phase variance above the combined period-11 and period-2 subspaces.
// Contrasts within each of eleven pairs remove the period-11 fit. Weighted
// centering of the parity-aligned contrasts removes the remaining period-2 fit.
export function specific22(signal,a,n){
  let numerator=0,denominator=0;
  for (const v of signal){
    let all=0,sq=0,q=0,w=0,z=0;
    for (let j=0;j<11;j++){
      let s=0,t=0,m=0,l=0;
      for(let p=a+j;p<a+n;p+=22){const y=v[p];s+=y;sq+=y*y;m++;}
      for(let p=a+j+11;p<a+n;p+=22){const y=v[p];t+=y;sq+=y*y;l++;}
      const d=(s/m-t/l)*(j%2?-1:1),u=m*l/(m+l);
      w+=u;z+=d*u;q+=d*d*u;all+=s+t;
    }
    numerator+=q-z*z/w;denominator+=sq-all*all/n;
  }
  return denominator>1e-15?Math.max(0,Math.min(1,numerator/denominator)):0;
}
