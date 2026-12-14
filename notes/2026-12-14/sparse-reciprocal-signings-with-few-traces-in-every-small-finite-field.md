# Sparse reciprocal signings with few traces in every small finite field

Fix $T>1$. Let $N$ tend to infinity, and let $0<\rho=\rho_N<1/2$ tend to zero with
```math
               \rho\ln(1/\rho)\ln N\longrightarrow\infty,
               \qquad K=\rho(N-1).
```
Independently retain each pair $N-j,N+j$, $1\le j<N$, with probability $\rho$. Keep both endpoints and the middle. In any reciprocal signing put coefficient one at both endpoints, a sign at the middle and a common sign on the two sites of each retained pair. Write the signed polynomial as $F=X^N Q(X+X^{-1})$. A positive lower proportion of these masks, depending only on $T$, have the following properties together.

1. Every irreducible factor of **every reciprocal signing** has Mahler measure greater than $T$. In particular, for any fixed $\epsilon>0$ we can take $T=T(\epsilon)$ so that every such factor retains at least $(1-\epsilon)a$ of the original $a$ positions with distinct sums at every marked width.
2. For a deterministic signing specified below, simultaneously in **every prime power** $q\le K$, the number of distinct roots of $Q$ in $\mathbb F_q$ is
```math
                r_q\ll \sqrt q+\ln N+q^2/K.                          \tag{1}
```
3. The same signing has a reciprocal irreducible factor of degree $2s$ with $s>N^{1/5}$ and a conjugate on the unit circle. Every root of its trace polynomial modulo any prime is also a root of the host trace polynomial.

Thus, at the scale $q\sim As\ln\ln s/(\ln s)^2$ for any fixed $A>0$, this factor has $r_q/q\to0$ uniformly along such choices of finite fields. Here $N^{1/5}<s\le N$, $\ln N=o(q)$, and $q=o(K)$ follows from the assumption on $\rho$. This gives positive extraction on inputs where the positive-proportion trace-root hypothesis fails across the whole scale. The constructed factor may have several expanding conjugates. The lower proportion above is over supports, while (1) holds for the prescribed signs. [Trace-root hypothesis](trace-roots-in-fields-of-size-below-the-degree-over-its-logarithm.md) · [All-width large-measure bound](how-many-original-positions-survive-at-large-mahler-measure.md) · [Prime transfer](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## A probability bound for consecutive trace columns

Define $D_0=2$, $D_1=Y$, $D_{j+2}=Y D_{j+1}-D_j$. Thus $D_j(X+X^{-1})=X^j+X^{-j}$. For fixed signs $\sigma_j$ and $c$ the trace polynomial is
```math
                  Q=D_N+c+\sum_{j=1}^{N-1}\sigma_j\xi_j D_j,
```
where the $\xi_j$ are the independent indicators. For a monic $G\in\mathbb F_p[Y]$ of degree $m\ge1$, assume either $p$ odd or $G(0)\ne0$. In $R=\mathbb F_p[Y]/G$, every $2m$ consecutive columns $D_j$ span $R$. Indeed the polynomial $X^mG(X+X^{-1})$ has degree $2m$ and constant one. It is a recurrence polynomial in the shift on $D_j\bmod G$ by the two-sided power identity. One can also check the recurrence in $R[X]/(X^2-YX+1)$, a free $R$-module in which $X$ is a unit. Thus the span on any $2m$ consecutive indices equals the span of the whole sequence. In odd characteristic $D_0,\ldots,D_{m-1}$ are a basis by their leading coefficients. In characteristic two $D_1,\ldots,D_m$ are $Y$ times a triangular monic basis and $Y$ is a unit under the hypothesis. The signs preserve these spans.

Put $L=\lfloor(N-1)/(2m)\rfloor\ge1$. Choose a basis in each of the $L$ blocks. Fourier inversion on the additive group of $R$ bounds the probability of each prescribed value by the mean absolute characteristic function. Dropping sites outside the bases and applying Hölder with exponent $L$ gives
```math
 \Pr(G\mid Q\bmod p)
 \ \le \left[\frac1p\sum_{u=0}^{p-1}
      (1-4\rho(1-\rho)\sin^2(\pi u/p))^{L/2}\right]^m
 \ \le (p^{-1}+C/\sqrt{\rho L})^m.                                  \tag{2}
```
On each basis the dual evaluation vector runs over all of $\mathbb F_p^m$. For the second bound use $\sin(\pi u/p)\ge2u/p$ for $0\le u\le p/2$ and compare the decreasing Gaussian tail sum with its integral. For $p=2$ the exact bracket is $(1+(1-2\rho)^L)/2$. Also $\bar Q(0)=1$ in characteristic two because all positive-index $D_j$ have zero constant term there.

## Every factor of every signing

If a reciprocal signing has a monic irreducible factor $P$ with $M(P)\le T$, it has a monic reciprocal divisor $B=X^sG(X+X^{-1})$ of degree $2s$ and measure at most $T^2$. For a reciprocal factor take $B=P$. Linear factors at $1,-1$ are excluded by $\bar Q(0)=1$. For a nonreciprocal factor take $B$ to be the product of $P$ and its monic reversal, which are distinct divisors of $F$. All monic integral factors here have constant term of absolute value one. In either case $G$ is monic integral, and $G$ divides $Q$ over the integers: the reciprocal quotient $F/B$ has the same trace representation. Consequently $\bar G$ divides the binary trace polynomial shared by **all** signings of the mask. The number of possible $B$ at a given $s$ is at most $\exp(C_Ts/\ln(2s))$, by the census of integer polynomials with bounded measure. [Census and proof](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

For $s\le\sqrt N$ the binary form of (2) gives probability $(1+o(1))2^{-s}$ for divisibility as an upper bound, uniformly and including repeated factors of $\bar G$. If $\bar G(0)=0$ divisibility is impossible. The error is uniform since $\rho>(\ln N)^{-2}$ eventually. For larger $s$, with probability tending to one all the prefixes $1,\ldots,s-1$ have at least $\rho(s-1)/2$ occupied sites, by the binomial Chernoff bound and a union bound. Condition on all sites outside such a prefix. At most one prefix can give divisibility by a fixed $\bar G$: distinct prefixes differ by a nonzero polynomial of degree less than $s$, since the $D_j$ are monic of distinct degrees. The probability of a prescribed prefix meeting the occupancy threshold is at most
```math
                   \exp[-(s-1)\rho\ln(1/\rho)/2].
```
Summing over the census for $s>\sqrt N$ costs $o(1)$ by the hypothesis. This argument charges the information in a sparse prefix and permits densities below $1/\ln N$, for example $1/(\ln N\sqrt{\ln\ln N})$.

It follows that the limiting upper probability of any such divisor with $s>m$ is at most $2^{-m+o(m)}$ as $m\to\infty$. For fixed $m$ require the binary trace polynomial to have no irreducible factor of degree at most $m$. It already omits $Y$. Modulo the product of all the others its distribution tends to uniform. Indeed each nontrivial additive character is nonzero on at least one basis column per block, so the absolute Fourier bias is at most $(1-2\rho)^L\to0$ for this fixed modulus. The Chinese remainder theorem gives limiting probability $\prod_g(1-2^{-\deg g})\gg1/m$, using at most $2^j/j$ monic irreducibles in degree $j$. Choose $m=m(T)$ so this lower bound exceeds twice the census tail. This excludes all $s$ simultaneously on a positive lower proportion of masks. [Earlier bound for uniform unrestricted masks](which-coefficient-prefixes-can-extend-to-a-signed-polynomial-of-small-mahler-measure.md#all-sufficiently-large-factors-of-an-unrestricted-binary-mask)

## Bounding all the finite-field root counts at once

Take any fixed signs, independent of the support. For $q=p^f$, at most $2\sqrt q$ elements lie in proper subfields if $f>1$, by summing $p^j$ for $j\le f/2$. The other roots come in entire Frobenius orbits of length $f$. Each selection of $m/f$ such orbits is the root set of one monic polynomial $G$ over $\mathbb F_p$ of degree $m$. There are at most $(eq/m)^{m/f}$ choices for any fixed multiple $m$ of $f$. If $p=2$ we may omit the orbit of zero. A root count including at least $m$ full-degree elements therefore has probability at most
```math
              \left[(eq/m)^{1/f}
                     (p^{-1}+C'\sqrt{m/K})\right]^m                 \tag{3}
```
when $m\le q\le K$ and $N$ is sufficiently large. Here (2) applies with $L\ge(N-1)/(4m)$.

Take $m$ to be the least multiple of $f$ above $B(\sqrt q+\ln N+q^2/K)$ for a sufficiently large absolute $B$. If $m>q$, the asserted bound follows directly, since $f=O(\sqrt q)$. Otherwise the part of the bracket coming from $p^{-1}$ equals $(e/m)^{1/f}\le p^{-1/2}$ since $m\ge e\sqrt q$. The other part is at most $eC' q/\sqrt{mK}$ since $eq/m\ge1$ and $f\ge1$. Choose $B$ so that the bracket is below $0.9$, and so $N(0.9)^{B\ln N}=o(1)$. Summing over the at most $N$ prime powers proves (1) with probability tending to one. In particular it applies jointly with the all-signings lower bound. The bound concerns roots in the field itself, including at primes of bad reduction, and counts each distinct value once.

## A reciprocal factor of growing degree on the same masks

Set $J=\lfloor N^{1/4}\rfloor$. On the indices $j\equiv J\pmod{2J}$ prescribe positive signs. In each other residue class modulo $2J$ prescribe alternating signs in increasing order. Set $c=1$. At the angles $\theta_i=\pi i/J$, $0\le i\le J$, each special index has $D_j(2\cos\theta_i)=2(-1)^i$. The signed sum of the evaluations in each other class has absolute value at most two before thinning, since its cosine is constant on the class. Thus
```math
   \mathbb E Q(2\cos\theta_i)
         =(-1)^i\big(K/J+O(\rho)\big)+O(1+\rho J).
```
The random part has variance at most $4K$ and independent summands bounded by two after centering. Bernstein's inequality and a union bound give the prescribed alternating signs at every grid point with probability tending to one, since $K/J^2\gg\ln N$. Consequently $Q$ has at least $J$ distinct real roots in $(-2,2)$.

Put $u=\lfloor N^{1/5}\rfloor$. With probability tending to one, the binary factorization of $\bar Q$ has total degree less than $J$, counted with multiplicity, among factors of degree at most $u$. To verify this, for an irreducible $g\ne Y$ of degree $j\le u$ cap its multiplicity at $t_j=\lceil3u/j\rceil$. For every $1\le t\le t_j$, (2) bounds $\Pr(g^t\mid \bar Q)$ by $(1+o(1))2^{-jt}$ uniformly, since $jt\le4u$. A union bound over at most $2^{u+1}$ irreducibles shows the probability of reaching any cap is $o(1)$. The expected total capped degree is $O(u)$ by summing $(2^j/j)j\sum_{t\ge1}2^{-jt}$ over $j\le u$. Markov's inequality gives the claim since $u=o(J)$.

All integral irreducible trace factors of degree at most $u$ together contribute at most that small-factor degree after binary reduction, by monicity and multiplicativity, including repeated factors. Hence at least one root $y\in(-2,2)$ has degree $s>u$. Its real field $\mathbb Q(y)$ admits no root of $X^2-yX+1$ in that embedding. Adjoining one gives degree $2s$ over $\mathbb Q$ and the required irreducible reciprocal factor of $F$. All the asserted events hold on a positive lower proportion of the masks. For a fixed resulting factor $P$ of degree $d$ let the original prime $p$ run through its splitting primes in a dyad $[X,2X]$. Chebotarev gives $\gg_P X/\ln X$ such primes. The nonzero resultants of $P$ with $T^k-1$ for $k\le\lceil\log_2(2X)\rceil$ have total log size $O_P((\ln X)^2)$, excluding only $O_P(\ln X)$ primes in the dyad. On the remaining primes any residue root has the requisite order. Every nonzero resultant with a signed word of the prescribed width $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ has absolute value at most $a^d M(P)^a<p$ eventually. Thus all binary equalities transfer on arbitrarily large original prime inputs. This construction treats a class of sparse trace inputs; the positive fraction for every eligible multiplier remains open.

## One exact finite mask

Take $N=32$, the middle site, and the six pairs with offsets $1,12,18,23,29,30$. Every one of the 128 reciprocal signings is irreducible by reduction modulo two, and every one has measure greater than $3/2$. Thus at least **one in six original positions** can be retained for any of them at every width, by $0.67/\lceil\ln(23)/(2\ln(3/2))\rceil=0.1675>1/6$. With middle coefficient one and negative pairs at offsets $12,18,30$, there are 23 trace roots in $(-2,2)$, and at most three distinct trace roots in each of the finite fields of size at most 256. [Extraction constant](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

The PARI/GP check below uses eight rounds of Graeffe root squaring. If the resulting monic degree-64 polynomial $W$ has a coefficient exceeding $\binom{64}{i}(3/2)^{256}$ in absolute value at position $i$, its elementary symmetric expression gives $M(F)^{256}=M(W)>(3/2)^{256}$.

```gp
a=[1,12,18,23,29,30]; n=32; d=2*n;
B=x^d+x^n+1+sum(i=1,#a,x^(n-a[i])+x^(n+a[i]));
if(!polisirreducible(B*Mod(1,2)),error("binary mask"));
gra(w)={my(e=sum(j=0,d\2,polcoef(w,2*j)*x^j),o=sum(j=0,(d-1)\2,polcoef(w,2*j+1)*x^j));e^2-x*o^2};
for(b=0,127,w=x^d+1+(-1)^bittest(b,6)*x^n+sum(i=1,#a,(-1)^bittest(b,i-1)*(x^(n-a[i])+x^(n+a[i])));for(t=1,8,w=gra(w));if(!sum(i=0,d,abs(polcoef(w,i))*2^256>binomial(d,i)*3^256),error("measure",b)));
D=vector(n+1);D[1]=2;D[2]=x;for(i=2,n,D[i+1]=x*D[i]-D[i-1]);
Q=D[n+1]+1+sum(i=1,#a,(-1)^bittest(38,i-1)*D[a[i]+1]);
if(polsturm(Q,[-2,2])!=23,error("real count"));
forprime(p=2,256,q=p;while(q<=256,if(poldegree(gcd(Q*Mod(1,p),(x^q-x)*Mod(1,p)))>3,error("finite-field count",q));q*=p));
```
