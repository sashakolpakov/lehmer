# A finite check for a family of reciprocal seven-term polynomials

For each integer $m\ge3$, put

~~~math
 P_m(X)=X^{2m}+X^{m+2}+X^{m+1}+X^m+X^{m-1}+X^{m-2}+1.
~~~

**The only members of Mahler measure one are $P_3=\Phi_7$ and $P_4=\Phi_6\Phi_7$. Every $m\ge5$ satisfies $M(P_m)>6/5$.** The tail proof locates at least $m/6-1$ distinct exterior roots for every $m\ge200$. An integer computation settles $5\le m<200$. These estimates concern the measure of the whole polynomial. They give the same margin for an irreducible factor when its cofactor is cyclotomic.

## Exterior roots at large degree

Write $z=e^w$ and $g(w)=1+2\cosh w+2\cosh(2w)$. Dividing $P_m(z)$ by $z^m$ gives $e^{mw}+e^{-mw}+g(w)$. On the imaginary axis, at every $|\theta|\le\pi/6$,

~~~math
             2+\sqrt3\le g(i\theta)\le5.
~~~

Indeed $2\cos\theta\ge\sqrt3$ and $2\cos(2\theta)\ge1$. Fix $m\ge200$, and use all the centers $i\theta_j$ with $\theta_j=(2j+1)\pi/m$ in this interval, for $j\in\mathbb Z$. On the closed disk $|w-i\theta_j|\le2/m$ one has $`|\mathop{\mathrm{Re}}w|\le1/100`$. Therefore

~~~math
 |g'(w)|\le2\cosh(1/100)+4\cosh(1/50)<6.01,
 \qquad \mathop{\mathrm{Re}}g(w)\ge2+\sqrt3-6.01/100>3.67.
~~~

Let $`A(w)=\mathop{\mathrm{arcosh}}(g(w)/2)`$ on the branch positive at the center. It is analytic on a neighborhood of the disk since $`\mathop{\mathrm{Re}}g(w)>2`$. Differentiation there gives

~~~math
 |A'(w)|=\frac{|g'(w)|}{\sqrt{|g(w)-2|\,|g(w)+2|}}
       \le\frac{6.01}{\sqrt{1.67\cdot5.67}}<2.
~~~

At the center $`A(i\theta_j)\le\mathop{\mathrm{arcosh}}(5/2)<\log 5`$, while $`A(i\theta_j)\ge\mathop{\mathrm{arcosh}}(1+\sqrt3/2)>\log(10/3)>6/5`$. For the middle strict inequality use $\cosh(\log(10/3))=109/60$. The derivative estimate now gives $|A(w)-A(i\theta_j)|\le4/m\le1/50$. In particular $|A(w)|<2$ and $`\mathop{\mathrm{Re}}A(w)>59/50`$.

The map $w\mapsto i\theta_j+A(w)/m$ takes the closed disk into itself and has Lipschitz constant at most $2/m<1$. At its unique fixed point $w_j$, we have $e^{mw_j}=-e^{A(w_j)}$ and $2\cosh(A(w_j))=g(w_j)$. Consequently $z_j=e^{w_j}$ is a root of $P_m$ with $m\log |z_j|>59/50$.

The centers are spaced $2\pi/m$ apart, so the disks of radius $2/m$ are disjoint. They all lie in $`|\mathop{\mathrm{Im}}w|<\pi`$, where exponentiation is injective. Their number is at least $m/6-1$, by the length $\pi/3$ of the center interval. Summing the logarithmic radii of these roots gives

~~~math
 \log M(P_m)>\frac{59}{50}\left(\frac16-\frac1m\right)
 \ge\frac{5723}{30000}>\log(6/5),\qquad m\ge200.
~~~

## An integer certificate in every remaining degree

For a monic polynomial $P$ of degree $d$ with roots $\alpha_1,\ldots,\alpha_d$, let $Q_k(X)=\prod_i(X-\alpha_i^k)$. Then $|Q_k(-1)|\le2^dM(P)^k$. Thus a single integer witness

~~~math
                     5^k|Q_k(-1)|>2^d6^k
~~~

proves $M(P)>6/5$. At the even degrees here, if $Q_k(X)=E(X^2)+X O(X^2)$, multiplication at opposite square roots gives $Q_{2k}(X)=E(X)^2-X O(X)^2$. Starting from $Q_1=P_m$, the powers of two through $4096$ provide a witness for every $5\le m\le199$. As $m$ increases, the first occurrences of new largest witness indices are

| $m$ | 5 | 8 | 9 | 24 | 57 | 94 | 185 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $k$ | 64 | 128 | 256 | 512 | 1024 | 2048 | 4096 |

The following PARI/GP check uses only integer polynomial arithmetic and exact comparisons. It also verifies both cyclotomic factorizations.

~~~gp
family(m) = x^(2*m)+x^(m+2)+x^(m+1)+x^m+x^(m-1)+x^(m-2)+1;
{
if(family(3)!=polcyclo(7) || family(4)!=polcyclo(6)*polcyclo(7),error("cyclotomic cases"));
records=List(); largest=0;
for(m=5,199,
  Q=family(m); d=2*m; k=1; found=0;
  for(j=1,12,
    ev=Polrev(vector(d/2+1,i,polcoef(Q,2*i-2)));
    od=Polrev(vector(d/2,i,polcoef(Q,2*i-1)));
    Q=ev^2-x*od^2; k*=2;
    if(5^k*abs(subst(Q,x,-1))>2^d*6^k,found=k;break)
  );
  if(!found,error("missing witness at m=",m));
  if(found>largest,largest=found;listput(records,[m,found]))
);
expected=[[5,64],[8,128],[9,256],[24,512],[57,1024],[94,2048],[185,4096]];
if(Vec(records)!=expected,error("record witnesses"));
print("All 197 cases through m=199 passed.");
}
~~~
