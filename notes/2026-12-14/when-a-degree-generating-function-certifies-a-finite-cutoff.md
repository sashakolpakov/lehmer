# When a generating function gives a finite degree cutoff

Write $R_k(P)=\Delta_k(P)/\Delta_{k-1}(P)$ for the coefficient-shift Gram determinant ratio of a monic reciprocal polynomial. The target is a common positive margin for $R_{d^2}(P)$ at unbounded degrees $d$. The fixed-polynomial generating function in $k$ is rational. Its first positive pole is exactly $1/M(P)^2$, so estimates of this pole as the polynomial varies require a further argument. Here is an infinite family for which the tail can be removed completely, followed by an effective sufficient condition for doing so on the full list. [Definitions and fixed-input generating function](what-is-finite-in-the-determinant-gap.md)

## An exact cutoff in the family containing Lehmer's polynomial

Put $A(T)=T^3-T-1$, $`A^*(T)=1-T^2-T^3`$ and $`F_n^\pm=T^nA\pm A^*`$, $n\ge1$. Range over the noncyclotomic monic irreducible factors $P$ of **both** families and put $d=\deg P$. Then

~~~math
 \min R_{d^2}(P)=\frac{29968795561458211947615}{20148679502331732000352}
                  \quad(1.4873826\ldots).
~~~

The minimum is attained by the degree-ten Lehmer polynomial at $n=8$ with the minus sign. The family and this appearance of Lehmer's polynomial are classical. The following argument computes the minimum of the finite-index determinant ratio. [Smyth, *Seventy years of Salem numbers*](https://arxiv.org/abs/1408.0195)

At the rational test point $x=5/4$ the generating function in the family index is

~~~math
 \sum_{n\ge1}F_n^\pm(x)z^n
     = A(x)\frac{xz}{1-xz}\ \pm A^*(x)\frac{z}{1-z}.
~~~

The two pole contributions are exact. For the plus sign the coefficient is $(-19(5/4)^n-161)/64$, which is negative for all $n\ge1$. For the minus sign it is $(-19(5/4)^n+161)/64$, negative for every $n\ge10$ because $19\cdot5^{10}-161\cdot4^{10}=16726139>0$.

Each of those hosts therefore has a real root above $5/4$. It has at most one root strictly outside the unit circle, counting multiplicities. Indeed $A$ has one real root above one and two conjugate roots strictly inside the circle (their squared modulus is the reciprocal of the real root). On $|T|=1$ one has $`|T^nA|=|A^*|`$. Applying Rouché to $`T^n A\pm u A^*`$ for $0<u<1$ and then letting $u$ tend to one proves the assertion. The hosts are monic with unit constant term. By Kronecker each noncyclotomic irreducible factor must contain the exterior root. Thus every such factor in the entire plus family and the minus tail $n\ge10$ has $R_{d^2}\ge M(P)^2>25/16$.

Only nine minus cases remain. For $n=1,\ldots,7$ the complete lists of cyclotomic indices, including multiplicities, are respectively

~~~math
 (1,2,3),\ (1,5),\ (1,2,8),\ (1,3,12),\ (1,2,18),
 \ (1,30),\ (1,1,1,2,3,5).
~~~

At $n=8$ the host is $(T-1)L$ for Lehmer's polynomial $L$. At $n=9$ it is $(T^2-1)Q$ with $Q=T^{10}-T^7-T^5-T^3+1$. Both residual polynomials are irreducible. Their exact ratios at $k=100$ are the claimed minimum and $2592377550748492938410813981/1592332911919678460587498563$, respectively. The former is below $25/16$ and the latter is above it. This finishes the full minimization over unbounded family indices.

~~~gp
A=x^3-x-1; rev=polrecip(A);
ids=[[1,2,3],[1,5],[1,2,8],[1,3,12],[1,2,18],[1,30],[1,1,1,2,3,5]];
for(n=1,7,if(x^n*A-rev!=prod(i=1,#ids[n],polcyclo(ids[n][i])),error("cyclotomics")));
L=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1; Q=x^10-x^7-x^5-x^3+1;
if(x^8*A-rev!=(x-1)*L||x^9*A-rev!=(x^2-1)*Q||!polisirreducible(L)||!polisirreducible(Q),error("residual factors"));
minor(P,k)={my(d=poldegree(P),C=matcompanion(P^2),B=C^k);matdet(matrix(d,d,i,j,B[d+i,d+j]))};
quot(P)=minor(P,100)/minor(P,99);
if(quot(L)!=29968795561458211947615/20148679502331732000352||quot(Q)!=2592377550748492938410813981/1592332911919678460587498563,error("ratios"));
if(quot(L)>=25/16||quot(Q)<=25/16||19*5^10<=161*4^10,error("cutoff"));
~~~

The same index $n\ge10$ works for **every Pisot seed** for the tail bound $R_{d^2}>25/16$. Let $A$ be the monic minimal polynomial of a Pisot number $\theta$, and let $x=5/4$. The smallest Pisot number gives $\theta>33/25$. Every other conjugate $u$ has $|u|<1$, hence $|1-xu|\le|x-u|$. Consequently

~~~math
       \frac{|A^*(x)|}{|A(x)|}\le\frac{x\theta-1}{\theta-x}
                   <\frac{65}{7}<(5/4)^{10}.
~~~

The middle fraction decreases with $\theta$ and the last comparison is $7\cdot5^{10}-65\cdot4^{10}=201935>0$. Since $A(x)<0$, both signs give a negative coefficient evaluation past the cutoff. The same exterior-root argument applies. This bound treats all these shifts in one step, including seeds of unbounded degree. [Smallest Pisot number and the uniform seed argument](ordinary-subset-growth-when-many-powered-trace-gcds-vanish.md#a-uniform-positive-class-independent-of-the-gcd-values)

## A degree cutoff with the seed also varying

The same exact minimum $R_{100}(L)$ holds for the noncyclotomic irreducible factors of $`T^nA\pm A^*`$ for **every Pisot seed $A$ and every $n\ge5$**. Across this class, every factor of degree greater than $15$ has $R_{d^2}>(61/50)^2$. The class allows both the seed degree and the shift to grow arbitrarily.

Take $t=61/50$, so $t^2>R_{100}(L)$. The preceding bound on $`|A^*(t)/A(t)|`$ shows that both hosts have a root exceeding $t$ whenever

~~~math
              \theta>\gamma_n(t)=\frac{t^{n+1}-1}{t^n-t}.
~~~

Indeed $\theta>t$ for every Pisot number, $A(t)<0$, and this condition gives $t^n>(t\theta-1)/(\theta-t)$. For fixed $t>1$ the threshold decreases in $n>1$, by writing it as $t+(t^2-1)/(t^n-t)$. Exact rational comparisons give $\gamma_9(t)<331/250$, below the smallest Pisot number, and $\gamma_5(t)<31/20$. Thus only shifts $5,6,7,8$ and Pisot seeds below $31/20$ need checking. Dufresnoy and Pisot's classification gives exactly seven such seeds, of degrees at most seven. Their eighth Pisot number is the exterior root of $X^6-2X^5+X^4-X^2+X-1$ and exceeds $31/20$. The surviving hosts have degree at most $7+8=15$. This gives a cutoff in the **factor degree**. [Dufresnoy and Pisot, final theorem](https://www.numdam.org/article/ASENS_1955_3_72_1_69_0.pdf#page=25) · [First eight minimal polynomials](https://numberdb.org/T300)

The 56 hosts have 49 occurrences of noncyclotomic irreducible factors and 35 distinct such factors. Computing each ratio at its own degree squared gives just one occurrence at or below $t^2$, namely $L$ at the first seed, shift eight and minus sign. Here is an independent check using direct Toeplitz determinants.

~~~gp
ratio(F)={my(d=poldegree(F),k=d^2,Z=F*polrecip(F),G=matrix(k,k,i,j,polcoef(Z,d+abs(i-j))));matdet(G)/matdet(G[1..k-1,1..k-1])};
{
seeds=[x^3-x-1,x^4-x^3-1,x^5-x^4-x^3+x^2-1,x^3-x^2-1,x^6-x^5-x^4+x^2-1,x^5-x^3-x^2-x-1,x^7-x^6-x^5+x^2-1];
L=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1; t=61/50; seen=Map(); low=List(); total=0;
if((t^10-1)/(t^9-t)>=331/250||(t^6-1)/(t^5-t)>=31/20||subst(seeds[1],x,331/250)>=0,error("thresholds"));
if(subst(x^6-2*x^5+x^4-x^2+x-1,x,31/20)>=0,error("eighth seed"));
for(i=1,#seeds,for(n=5,8,forstep(s=-1,1,2,
  v=factor(x^n*seeds[i]+s*polrecip(seeds[i]))[,1];
  for(j=1,#v,F=v[j];if(poliscyclo(F),next);total++;
    if(!mapisdefined(seen,F),mapput(seen,F,ratio(F)));
    if(mapget(seen,F)<=t^2,listput(low,[i,n,s,F]))))));
if(total!=49||#seen!=35||Vec(low)!=[[1,8,-1,L]],error("census"));
if(ratio(L)!=29968795561458211947615/20148679502331732000352,error("minimum"));
}
~~~

The unrestricted list also includes inputs outside this result. In particular, Boyd's theorem represents every Salem number using shift one and a variable Pisot seed. The argument here supplies no cutoff for that class or for general reciprocal units with several exterior roots. [Smyth, section 3.1, on Boyd's shift-one theorem](https://arxiv.org/pdf/1408.0195#page=6)

## What would certify a cutoff for all degrees?

For each $j\ge4$, let $C_{2j}$ be the least positive integer $m$ for which $R_{(2j)^2}(P)\ge1+1/m$ for the whole admissible degree-$`2j`$ list, taking zero on an empty list. Put $B_j=\max_{4\le i\le j}C_{2i}$, $B_0=B_1=B_2=B_3=0$ and $J_j=B_j-B_{j-1}$ for $j\ge1$. Every entry can be computed exactly. Voutier’s degree estimate gives $B_N\le U(N)=\lceil16(\ln(2N))^3\rceil$ for $N\ge4$, since $\ln\ln(2j)\ge\ln\ln8>1/2$ for $j\ge4$. The uniform gap is exactly boundedness of $B_j$, equivalently eventual vanishing of the nonnegative integer increments $J_j$. [Exact definition of the degree list and Voutier bound](what-is-finite-in-the-determinant-gap.md)

Suppose an identity is proved in the **degree index** of the form

~~~math
           \sum_{i=0}^s q_i(j)J_{j+i}=0
           \qquad(j\ge j_0),\qquad
           q_i\in\mathbb Q[j],\quad q_s\ne0,\quad s\ge1.
~~~

Choose $`j_*`$ at least $j_0$ and beyond every integer root of $q_s$. Choose $N$ with $`\lfloor(N-j_*+1)/s\rfloor>U(N)`$. Such an $N$ is computable from the recurrence because $U(N)=o(N)$. At most $B_N$ increments through $N$ are nonzero. Partition the indices starting at $`j_*`$ into disjoint blocks of length $s$. One complete block consists entirely of zeros. The recurrence forces all later increments to vanish. Computing through $N$ now supplies a verified margin, for instance $1/\max(1,B_N)$. This is an effective way to cut off the tail given a globally proved recurrence; fitting a recurrence to its first values does not establish that hypothesis.

There is an analytic test for the same issue. If $\sum_{j\ge1}J_j z^j$ is not a polynomial, its radius is one by integrality, infinite support and the polylogarithmic upper bound. It cannot be rational, since a rational series satisfies an eventual constant-coefficient recurrence and the zero-block argument applies. The Pólya–Carlson theorem therefore gives a natural boundary on the unit circle. Thus analytic continuation through even one point would prove a finite tail; extracting a numerical cutoff still requires effective information. [Pólya–Carlson theorem](https://people.math.ethz.ch/~airibar/Polya_Carlson.pdf)

One can also give a numerical cutoff from a finite-field generating-function identity. Let $L_j=\lfloor\log_2(1+B_j)\rfloor$, and let $e_j$ be one when $L_j>L_{j-1}$ and zero otherwise. The number of ones through $N$ is $O(\ln\ln N)$. If one proves a nonzero polynomial identity $Q(z,F(z))=0$ for the actual series $F(z)=\sum_{j\ge1}e_j z^j$ over $\mathbb F_2$, then **it suffices to compute through $D=\max(4,\deg_z Q)$**. For every later degree the integer margin budget obeys $B_j\le 2^{L_D+1}-2$.

Indeed, infinite support at positions $n_1<n_2<\cdots$ would give unbounded ratios $n_{i+1}/n_i$, since bounded ratios imply at least a constant times $\ln N$ ones through $N$ along the support. Truncate $F$ to $S_i$ through $n_i$. The polynomial $Q(z,S_i)$ is divisible by $z^{n_{i+1}}$ and has degree at most $\deg_z Q+n_i\deg_Y Q$ unless it is zero. Infinitely many gaps exceed that bound. The resulting distinct polynomial roots $S_i$ of $Q$ over $\mathbb F_2(z)$ are impossible. Thus $F$ is polynomial. Factoring $Y-F(z)$ out of $Q(z,Y)$ in $\mathbb F_2[z,Y]$ proves $\deg F\le\deg_z Q$ for nonconstant $F$, and constant $F$ has no later jumps either. This proves the cutoff. For the full admissible list, an identity or continuation of the required kind is still missing.
