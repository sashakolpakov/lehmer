# How often additive returns may pass different cyclotomic tests

Let $U,V$ be independent uniform binary words of width $a$ and $W=U-V$ their signed difference polynomial. Work in the additive group of prime order $p$ at a multiplier $x$ of order at least $\lceil\log_2p\rceil$, with the original width $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$. Write $Y_a(x)$ for the number of distinct ordinary readings and $R$ for the event $W(x)=0$. Conditioned on $R$, each **ordered equal pair** has the same probability, including pairs of identical words.

Fix $0<\theta\le1$ and $\gamma>0$. Say a difference passes if there exist integers $1\le L,K\le a$, allowed to depend on that difference, such that
```math
        LK^2\ge\gamma a,\qquad
        \deg\gcd(W,(T^L-1)^K)\ge\theta LK .                             \tag{1}
```
The gcd may be taken over $\mathbb Q$ or over the original $\mathbb F_p$. Put $\beta_x=\Pr(\text{passes}\mid R)$ and
```math
        \sigma=\frac{\theta}{2}\min\!\left(\frac12,
                                      \frac{3\theta^2\gamma}{64}\right).
```
At every original width $a\ge6$,
```math
                      Y_a(x)\ \ge
              \ \frac{\beta_x}{a^2}\,2^{\sigma a-2\sqrt a}.                \tag{2}
```
A fixed positive conditional percentage therefore suffices for a fixed positive exponential rate. Even $\beta_x=2^{-\eta a+o(a)}$ suffices for any $\eta<\sigma$. The witnesses may use different exponents, multiplicities, and disjoint sets of roots for different pairs. Conversely, on any sequence with $Y_a(x)=2^{o(a)}$, only a fraction at most $2^{-(\sigma-o(1))a}$ of the ordered equal pairs can pass **any** test (1). Establishing a sufficient percentage at every eligible mark remains open.

Equation (2) also yields a positive fraction of sites on a single dissociated mask. If $\liminf a^{-1}\log_2Y_a(x)\ge c>0$, the fraction is at least $h_2^{-1}(c)-o(1)$, where $h_2$ is binary entropy in bits on $[0,1/2]$. Indeed choose the lexicographically least word for each endpoint. Each coordinate set shattered by these representatives is dissociated: any two equal patterns on it would let one improve a representative containing the larger pattern there. Sauer–Shelah now bounds their number by $\sum_{j\le D}\binom aj$ for largest dissociated mask size $D$. [Counting one representative per endpoint](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum)

## A uniform mask for every fixed set of enough roots

We use the integer moment bound
```math
 b(k)=\max\!\left(k,1+\left\lfloor
                 \frac34\left\lfloor\frac{k+1}{2}\right\rfloor^2
                               \right\rfloor\right)\ge\frac{3k^2}{16}.
```
Every nonzero signed polynomial on at most $b(k)$ consecutive sites has order at one below $k$. The squared Fejér kernel of degree less than $k$ tests its moments against a weight of one at the first occupied site and total absolute weight below one at all later sites. [Exact Fejér estimate](dissociated-power-positions-from-the-squared-cyclotomic-multiplicities-of-one-gcd.md#detecting-a-signed-word-by-its-first-moments)

Fix $L,k,d$ with $1\le d\le L\le a$. Use the first $b(k)$ available positions in each of the first $d$ lanes modulo $L$. This mask has at least
```math
                         m=d\min(\lfloor a/L\rfloor,b(k))                \tag{3}
```
sites. It distinguishes binary words on the mask modulo $\prod_{z\in S}(T-z)^k$ for **every** fixed set $S$ of at least $d$ distinct $L$-th roots, using the same mask. In fact write a nonzero mask difference as $\sum_{r<d}T^r V_r(T^L)$ and take the smallest order $j<k$ at one of its nonzero lanes. After division by $(T^L-1)^j$, its values at $L$-th roots are given by a nonzero polynomial in $T$ of degree below $d$, formed from the first surviving lane coefficients. This polynomial cannot vanish on $S$.

For a fixed $S$, condition on $V$ and on the digits of $U$ outside this mask. At most one assignment to its remaining digits gives $W$ divisible by the indicated product. Thus that event has probability at most $2^{-m}$ under the original independent sampling. Over the rationals, the set of $L$-th roots where $W$ has multiplicity at least $k$ is a union of complete primitive-root classes. There are at most $2^{\tau(L)}$ such unions, where $\tau$ is the divisor-counting function. Only this last union bound uses the rationality of the coefficients.

If (1) holds, choose $k=\lceil\theta K/2\rceil$. Let $e$ be the number of $L$-th roots where the multiplicity is at least $k$. Counting multiplicities capped at $K$ gives $\theta LK\le (k-1)L+(K-k+1)e$, hence $e\ge\theta L/2$. Use $d=\lceil\theta L/2\rceil$. Since $\lfloor a/L\rfloor\ge a/(2L)$, (3) gives $m\ge\sigma a$. The zero polynomial satisfies the same event by divisibility. Summing over the choices of $L,K$ and the root classes gives
```math
 \Pr(\text{passes})\le a^2 2^{2\sqrt a-\sigma a},
```
using $\tau(L)\le 2\sqrt L$. Finally $\Pr(R)\beta_x\le\Pr(\text{passes})$ and $\Pr(R)\ge1/Y_a(x)$ by Cauchy–Schwarz. This proves (2). If only a fixed menu of $J$ root sets is tested, each distinguishing at least $m$ sites, the corresponding sharper bound is $Y_a(x)\ge\beta_x 2^m/J$.

To work directly at $p$, the $L$-th roots are distinct since $p>L$. Each is a reduced primitive root of some order $q\mid L$. If an integer Hasse derivative $W^{[j]}$ vanishes at one such root in characteristic $p$, its resultant with $\Phi_q$ is divisible by $p$. Its absolute value is at most $(a2^a)^{\varphi(q)}\le(a2^a)^a<p$, using $p>2^{2^a-1}$ and $a\ge6$. Thus $\Phi_q$ divides the derivative over $\mathbb Q$. Applying this at all $j<k$ shows that high multiplicity at one reduced primitive root forces that multiplicity at the complete characteristic-zero class. Divisibility over the integers reduces back to all the corresponding roots. This proves equality of the two gcd degrees in (1).

## Requiring the test only on minimal supports

For a direct mask certificate fix $L,k,d$. Suppose every inclusion-minimal signable support at the given input has some returning signing with at least $d$ distinct $L$-th roots of multiplicity $k$. Then the very mask in (3) is dissociated at $x$. If it contained a return it would contain an inclusion-minimal signable support. Its stipulated signing would contradict the first surviving moment argument. This version permits arbitrary violations on larger supports. It needs no global common factor and automatically passes the weighted cap on the retained sites.

The same reasoning permits a distribution of multiplicity thresholds. Suppose every tested minimal return has at least $d_j$ distinct $L$-th roots of multiplicity $j+1$, with $d_j$ nonincreasing in $j$. Use $b(K_r)$ sites in lane $r$, where $K_r$ is the number of indices $j\ge0$ with $r<d_j$. Ignore zero-length lanes. At the first nonzero moment $j$ of a hypothesized return, only lanes $r<d_j$ can contribute, yet its coefficient polynomial must vanish at $d_j$ distinct roots. This gives the sum of the retained lengths by the same argument, even when the individual returns share no roots.

## An original prime family with incompatible roots

Take the irreducible nontorsion unit polynomial
```math
                        Q=T^8+T^6-T^4+2T^3-T^2+1 .
```
At a root of $Q$, the 4,096 width-12 words have 4,080 endpoints. There are 16 unordered colliding pairs of distinct words. Four differences vanish only at $+1$ among the two signs, and twelve only at $-1$. The gcd of all differences is exactly $Q$ and has no cyclotomic factor. The following PARI/GP block checks every equal pair.

```gp
check(b)=if(!b,error("failed check"));
Q=x^8+x^6-x^4+2*x^3-x^2+1;
check(polisirreducible(Q) && !poliscyclo(Q));
fibers=Map(); G=0; counts=[0,0];
{for(v=0,4095,my(w=Polrev(vector(12,i,bittest(v,i-1))),key=w%Q,J);
 if(!mapisdefined(fibers,key,&J),mapput(fibers,key,[w]),
   for(j=1,#J,my(f=w-J[j],u=(subst(f,x,1)==0),t=(subst(f,x,-1)==0));
     check(u+t==1); counts[1]+=u; counts[2]+=t; G=gcd(G,f));
   mapput(fibers,key,concat(J,[w]))));}
check(#fibers==4080 && counts==[4,12] && G/pollead(G)==Q);
```

For every sufficiently large prime $u$, the $u$-th root of a root of $Q$ has full relative degree $u$ by the relative-norm argument. Its width-$`12u`$ readings separate into $u$ independent width-12 lanes. All actual inclusions and exclusions of equalities are realized at large-order marks in the original prime dyads. The full rational gcd is $Q(T^u)$: divisibility follows lane by lane, and substituting $T^u$ into the base differences gives the reverse divisibility by Bézout over $\mathbb Q[T]$. At the realized marks the full modular gcd has no common root of order at most the width, by the resultant bound for each individual signed difference. [Relative-degree and dyad argument](dissociated-power-positions-from-the-squared-cyclotomic-multiplicities-of-one-gcd.md#a-nonempty-return-gcd-with-a-cubic-zero-at-one)

An inclusion-minimal return is confined to one lane, so it is divisible by $T^u-1$ or $T^u+1$. The mask certificate with $L=2u$, $k=1$, $d=u$ gives $u$ dissociated sites, a fraction $1/12$. For the average test, a random ordered equal pair has independent conditionally equal lane pairs. Among the 4,128 ordered equal base pairs, 4,104 vanish at $+1$, 4,120 at $-1$ and 4,096 at both. The whole difference is divisible by $T^u-1$ precisely when every lane difference vanishes at $+1$, and likewise for the minus root and $T^u+1$. Thus the conditional fraction passing this two-element menu is **exactly**
```math
          \beta_u=(171/172)^u+(515/516)^u-(128/129)^u .
```
It tends to zero exponentially, while $Y_{12u}\ge 2^{u-1}\beta_u$ still has a fixed positive rate. The independently known count in this example is $4080^u$. The example verifies that common torsion factors and a positive limiting success percentage are both dispensable in this criterion.
