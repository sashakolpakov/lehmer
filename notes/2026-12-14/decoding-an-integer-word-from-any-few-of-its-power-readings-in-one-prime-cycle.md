# Decoding an integer word from any few of its power readings in one prime cycle

In the additive group of prime order $p$, read a word $w=(w_0,\ldots,w_{a-1})$ at a scalar $x$ by $W(x)=\sum_{j<a} w_jx^j$. Set $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$. The original experiment uses ordinary binary words. Write $Y_a(x)$ for their number of different readings. Write $r_a(x)$ for the largest number of positions on which the nonempty binary subsets summing to any one value have total weight at most one, with weight $2^{-|S|}$ for a subset $S$.

We will also test the same readings with a larger alphabet. For large $a$, put $u=\lfloor\ln a\rfloor$, $t=\lfloor u^{1/3}\rfloor$, $\delta=u^{-1/2}$. Take any integer $2\le s\le t$ and put
```math
  B=\left\lfloor p^{(1-\delta)s/a}\right\rfloor,\qquad
  x_i=b^i\pmod p\quad (u+1\le i\le u+t).
```
Require that each $x_i$ have order greater than $p^{19/40}$ and that **every choice of $s$ of these readings distinguish all words on the alphabet $0,\ldots,B-1$**. The number $B^a$ of messages satisfies $\ln(B^a)/\ln p=s-o(1)$ uniformly in $s$. Each set of $s$ readings has only $p^s$ possible outputs.

There are two conclusions for the original binary words.

* At **every** input satisfying the decoding requirement, the first $(1-o(1))a/s$ positions at **each** $x_i$ already have distinct binary sums. This is a bound on a specified prefix, uniform in $2\le s\le t$.
* If $s=s(a)\to\infty$, the restricted worst rate, even when measured by the **best** of the $t$ scalar readings, tends to the unrestricted worst rate. This holds separately for $\log_2 Y_a/a$ and $r_a/a$, taking the minimum over these inputs in each dyad $2^{n-1}<p<2^n$. The original worst rates are the infima over nontorsion units and all widths. In particular a uniform positive rate on this one class of prime-cycle inputs would give it on all original inputs. All $t$ scalar observations are in the same prime field at consecutive powers of one multiplier.

## A lower bound at every individual scalar

For a given scalar let $d$ be the largest length of its initial prefix with distinct binary subset sums, capped at $a$. If $d<a$, it has a signed relation of degree $d$ with leading coefficient one after sign normalization. Denote that relation by $F$. Reduce powers of $T$ modulo the monic integer polynomial $F$. Starting with the coefficient vector of $1$, each multiplication by $T$ at most doubles the maximum absolute coefficient: each new entry is the previous entry one position below minus the previous top entry times a coefficient of $F$. Hence the remainders of all alphabet-$`B`$ words have integer coefficients of absolute value less than $B2^a$. The total number of scalar readings is at most $(1+2^{a+1}B)^d$.

Take this scalar and any $s-1$ other readings. They distinguish $B^a$ words, and the other readings together have at most $p^{s-1}$ values. Consequently
```math
 d\ \ge\ \frac{a\ln B-(s-1)\ln p}{\ln(1+2^{a+1}B)}
       \ =\ \frac{a}{s}(1-o(1)).                                      \tag{1}
```
For the asymptotic estimate $s\delta\le u^{-1/6}$ and $a^2=o(\ln p)$. The case $d=a$ meets the bound directly. This proof needs only joint injectivity at one set of $s$ readings containing the scalar in question. It applies to arbitrary scalar nodes.

## Realizing the restricted experiment in every prime dyad

Fix a nontorsion algebraic unit $z$ of degree $d$ and logarithmic measure $H$, with exponent-gcd-one minimal polynomial $P$ such that $P(T^j)$ is irreducible for all positive integers $j$. First keep this source fixed as $n$ grows. Put
```math
  L=\mathop{\mathrm{lcm}}(u+1,\ldots,u+t),\qquad
  h=L\left\lceil\frac{a(u+t)}{sdL}\right\rceil,\qquad \beta^h=z .
```
Here $L\le (u+t)^t=a^{o(1)}$. For $u<i\le u+t$, the minimal polynomial of $\beta^i$ is $P(T^{h/i})$. It has degree $D_i=dh/i$ and logarithmic measure $H$, since $i\mid h$. Uniformly in $s,i$ one has
```math
         a/s\le D_i\le(1+O(u^{-2/3}))a/s.                              \tag{2}
```
The estimate accounts both for $(u+t)/(u+1)$ and for rounding $h$ by at most $L$. The $t$ polynomials have distinct degrees, so they are pairwise coprime over the rationals. Any $s$ of them have total degree at least $a$.

At each sufficiently large $n$ there are $X^{1-o(1)}$ primes in $(X,2X)$, $X=2^{n-1}$, at which $\beta$ has a scalar reduction $b$ of order at least $p^{0.49}$. Here are the estimates needed to apply the degree-one prime count at a moving field. Its degree $D=dh$ is $O(a\ln a)$ for the fixed source, and the discriminant of the power basis has log absolute value at most $D\ln D+(2D-2)H$. Therefore $\ln(3|\Delta_{\mathbb Q(\beta)}|)+D\ln(2D)=o(\ln X)$, which gives $X^{1-o(1)}$ primes with a degree-one place in this dyad. A prime with any scalar image of order below $(2X)^{0.49}$ divides $\prod_{j\le(2X)^{0.49}}N(\beta^j-1)$. This nonzero integer has log magnitude $O(D X^{0.49}+H X^{0.98})$ by the root-product bound. Removing all its prime divisors in the dyad leaves $X^{1-o(1)}$ choices. At every retained prime $b^i$ has order at least $p^{0.49}/(u+t)>p^{19/40}$. [Degree-one prime count with the discriminant and exceptional term](../2026-12-13/realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md#an-effective-count-of-degree-one-reductions)

At any one of these primes, a difference $W$ of two alphabet-$`B`$ words has, if nonzero at $\beta^i$,
```math
    \ln\big|N_{\mathbb Q(\beta^i)/\mathbb Q} W(\beta^i)\big|
                      \le D_i\ln(aB)+(a-1)H <\ln p.
```
Indeed $(sD_i/a)(1-\delta)\le1-\delta/2$ for all sufficiently large $a$, and $D_i\ln a+aH=o(\delta\ln p)$. Thus a vanishing reading at $b^i$ forces $P(T^{h/i})\mid W$ over the integers. If it vanishes at $s$ readings, divisibility by their product and $\deg W<a$ give $W=0$. This proves the required decoding for every choice of coordinates. It also gives the full binary equality partition separately at each scalar.

## What each binary reading retains

For a unit $z$, write $\rho(z)=\inf_m r_m(z)/m$ and $\gamma(z)=\inf_m (\log_2 Y_m(z))/m$. Both are limits, by subadditivity. At node $i$, split the $a$ binary sites into $h/i$ rows by their exponents modulo $h/i$. The elements $1,\beta^i,\ldots,(\beta^i)^{h/i-1}$ are a basis over $\mathbb Q(z)$. Each row is an ordinary reading at $z$ and different row tuples give different values. All row lengths are $\lfloor a/(h/i)\rfloor$ or $\lceil a/(h/i)\rceil$. By (2) these are $(1+o(1))sd$ if $s\to\infty$. The log supports add, so uniformly at all $t$ nodes,
```math
                         \frac{\log_2 Y_a(b^i)}a\longrightarrow\gamma(z).
```
The weak weighted rank is bounded above by the sum of the separate row ranks, since every restriction of a passing mask passes. It is bounded below by the sum of the ranks with the empty subset included, since the full fiber weights multiply across independent rows. At each fixed source those two row ranks divided by their width have the same limit. Thus also $r_a(b^i)/a\to\rho(z)$ uniformly in $i$. [Equality of the two limiting weighted fractions](the-limiting-weighted-fraction-at-any-one-sublinear-exponent-gcd.md#including-the-empty-subset)

To pass to the two unrestricted infima, the same normalization works separately for either invariant. Removing a full exponent gcd preserves each limiting rate by the independent-row decomposition. Taking an actual $`j`$th root can only decrease either rate, since one may subdivide a word at that root into its $j$ residue classes and bound the joint output by the product of the row supports, or restrict a passing mask to each row. The terminating descent using these two operations gives an exponent-gcd-one source admitting every irreducible substitution, with rate at most that of the starting source. Choose a starting source arbitrarily close to the desired infimum and then hold its normalized source fixed in the preceding construction. Every eligible prime input at these short widths itself has either a discrete binary partition or precisely that of a nontorsion unit. This bounds all rates from below by the corresponding unrestricted infimum and proves the second assertion. [Normalization, including exceptional fourth powers](the-limiting-weighted-fraction-at-any-one-sublinear-exponent-gcd.md#choosing-one-polynomial-permitting-every-substitution) · [Exact lifting at the original prime width](../2026-12-13/a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)

The prefix guarantee (1) is asymptotically sharp at each individual scalar. For example take $P=T^2-T-1$ and its positive root $z=(1+\sqrt5)/2$. This is the least positive real unit greater than one of $\mathbb Q(\sqrt5)$: a unit strictly between $1$ and $z$ would have integral trace strictly between $0$ and $1$ at norm $-1$, or strictly between $2$ and $3$ at norm $1$. A proper factor of $T^h-z$ of degree $0<j<h$ would have constant coefficient a real unit of absolute value $z^{j/h}$, which is impossible. Thus all substitutions are irreducible. At each scalar the first $D_i$ binary sites are independent, and the signed substitution itself gives a collision on the first $D_i+1$ sites whenever $D_i<a$. Hence all the first collision positions in this example agree with (1) to relative error tending to zero.

## Three individually colliding readings at a 529-bit prime

Take $b=4195063$, $p=b^{24}-b^{12}-1$, $q=b^{12}-2$, and the nodes $b^3,b^4,b^6$ modulo $p$. Both $p$ and $q$ are prime. Since $q\mid p-1$ and $b^{(p-1)/q}\ne1\bmod p$, the order of $b$ contains $q$. As $q>p^{19/40}$ and $q>6$, every node meets the order bound. Here $n=529$ and the prescribed word width is $a=9$. The three strides illustrate the decoding argument with nonconsecutive nodes.

Each scalar has a signed collision in width nine. The lifted monic irreducibles are $T^8-T^4-1$, $T^6-T^3-1$ and $T^4-T^2-1$, respectively. They have common Mahler measure $\varphi=(1+\sqrt5)/2$ and distinct degrees. Nevertheless every two readings distinguish **all $2^{558}$ words** on the alphabet $0,\ldots,2^{62}-1$. Indeed for any difference $W$ of such words, a nonzero resultant with one of these factors has absolute value at most $(9\cdot2^{62})^8\varphi^8<48(9\cdot2^{62})^8<p$. Hence a zero reading implies divisibility by that factor over the integers. Any two of the factors have combined degree at least ten, while $\deg W\le8$. The individual binary support sizes are 448, 343 and 240 out of 512. Every pair has all 512 binary values.

```gp
b=4195063; p=b^24-b^12-1; q=b^12-2; B=2^62;
check(u)=if(!u,error("failed check"));
check(isprime(p) && isprime(q) && (p-1)%q==0 && q^40>p^19);
check(Mod(b,p)^((p-1)/q)!=1 && q>6);
check(logint(p,2)+1==529 && logint(529,2)==9 && 48*(9*B)^8<p);
strides=[3,4,6]; Z=apply(i->Mod(b,p)^i,strides);
F=apply(i->x^(24/i)-x^(12/i)-1,strides);
for(j=1,3,check(polisirreducible(F[j]) && subst(F[j],x,Z[j])==0));
W=vector(512,j,Polrev(vector(9,k,bittest(j-1,k-1))));
C=matrix(3,3,i,j,#Set(apply(w->[subst(w,x,Z[i]),subst(w,x,Z[j])],W)));
check(C==[448,512,512;512,343,512;512,512,240]);
```
