# Averaging sparse trace gcds over a prime interval

Let $B(X)=X^sQ(X+X^{-1})$ be the monic minimal polynomial of a reciprocal nontorsion unit and suppose no two distinct conjugates have a root-of-unity quotient. Set $H=\ln M(B)$ and
```math
 r_p=\deg\gcd(\bar Q(Y),Y^p-Y),\qquad
 R_X=\frac{\sum_{X\le p\le 2X}r_p\ln p}{\sum_{X\le p\le 2X}\ln p}.
```
For any fixed $1/2<\gamma<2$, take $X=s^\gamma$. Along every sequence of growing degree,
```math
    \liminf\frac{R_X}{(sX)^{1/3}}\ge c>0
           \quad\Longrightarrow\quad \liminf H\ge \frac{2c^3}{9}.       \tag{1}
```
In particular, at $X=s$, a weighted mean of at least $(1-o(1))s^{2/3}$ distinct trace roots gives **at least $3a/10$ positions with distinct subset sums, or $3a/7$ positions passing the weighted test at odds $1/2$**, on each original width $a$ for all sufficiently large Salem marks in the sequence. For the exterior root $b$ we have $b>b_0=156/125$ eventually, by (1) and the cubic lower Taylor bound on $e^{2/9}$. At $b_0$ the inequalities $b_0^{10}>b_0^7+b_0^4+2$ and $b_0^9>b_0^5+2b_0^2+1$ give the largest-term tests at slopes $10/3$ (one candidate) and $7/3$ (two candidates). Take positions $\lfloor10i/3\rfloor$ in the first case and $\lfloor7i/3\rfloor$ in the second for nonnegative $i$. [Largest-term tests for the two masks](the-density-of-a-mask-from-largest-term-comparisons.md#the-optimal-mask-for-a-largest-digit-interval-test)

Here the required fraction of the residue field tends to zero as $s^{-1/3}$. The primes may have unrelated values of $p-1$ and $p+1$. The single-field test at $p\asymp s$ uses a lower bound of order $s/\ln s$ for an individual prime. [Single-field theorem](trace-roots-in-fields-of-size-below-the-degree-over-its-logarithm.md) · [Transfer to the original list](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

## A finite bound on any collection of residue fields

Fix an integer $J\ge1$ and a finite set of primes. At each prime $p$ select any finite set of positive degrees $f$. Let $r_{p,f}$ count distinct residue roots of $Q$ of **exact** degree $f$ over $\mathbb F_p$. Put $q=p^f$ and $L=2Jr_{p,f}$. Define
```math
 D(L,q)=v\big((v-1)q+2u\big),\qquad L=vq+u,\quad 0\le u\lt q .
```
With $N=2Js$ and $\Delta=|\mathrm{disc}(Q)|$ we have
```math
 H\ge
 \frac{2J\ln\Delta+\sum_{p,f}D(2Jr_{p,f},p^f)\ln p-N\ln(4N-3)}
      {2(N-1)J(J+1)} .                                                \tag{2}
```
One can instead select a single extension $\mathbb F_{p^f}$ per prime and count all its trace roots, including ones of smaller degree. With several degrees per prime the exact-degree rule makes the charges disjoint. The factorization degrees may be obtained by polynomial gcds with $Y^{p^h}-Y$ and divisor inversion.

Use the signed trace maps $\pm D_k$, $1\le k\le J$, with $D_k(z+z^{-1})=z^k+z^{-k}$. Over characteristic zero all $N$ values on the $s$ trace roots are distinct. Equality of two signed traces forces their oriented powers to agree up to inversion and sign. Their absolute logarithmic heights give equality of the two positive strides. The ratio hypothesis and reciprocity then identify the inverse pairs and exclude an opposite sign, since an oriented power equal to the negative of its inverse would be torsion. Each signed layer is Galois invariant.

Form the monic integer polynomial on these $N$ images. Its discriminant contains $2J$ copies of the original trace discriminant: the within-layer divided differences are algebraic integers and their product is an integer. A coincidence between distinct residue labels supplies a further factor $p^2$ in absolute discriminant. Within a single layer only distinct source residues are paired, so division by their differences costs no valuation. Across layers take all lifts of the two specified residue labels in the two layers. The product of the corresponding differences has positive valuation and is fixed by inertia, hence has valuation at least one with $v_p(p)=1$. The same argument applies within a layer to the divided differences. Distinct unordered pairs of residue labels use disjoint factors even at ramified primes. [Multistride discriminant before adjoining the negative layers](when-powers-from-different-inverse-pairs-agree-at-large-order.md#one-polynomial-gcd-for-several-strides)

For a fixed $(p,f)$ the $L$ occupied labels give at most $q$ outputs because every signed trace map has integral coefficients. The least possible number of ordered pairs of distinct labels with equal output is $D(L,q)$ by balancing the occupancies. This also gives $D(L,q)\ge L^2/q-L$. For the archimedean bound use the basis $1,D_1,\ldots,D_{N-1}$ in the evaluation determinant. The sign has no effect on row norms because $D_i(-t)=(-1)^i D_i(t)$. The squared norm at a signed layer $k$ above an oriented root $|z|\ge1$ is at most $(4N-3)|z|^{2k(N-1)}$. Hadamard and the sum of the absolute strides $J(J+1)$ give (2).

## Optimizing the prime interval

Write $W=\sum\ln p$, $V=\sum p\ln p$, and $A=\sum r_p\ln p$ on $[X,2X]$. The prime number theorem and partial summation give $W\sim X$ and $V\sim 3X^2/2$. By weighted Cauchy–Schwarz the local term in (2) is at least
```math
             4J^2\sum\frac{r_p^2}{p}\ln p-2J A
                   \ge 4J^2 A^2/V-2J A .                            \tag{3}
```
Fix $0<c'<c$, put $R=c'(sX)^{1/3}$, and take $J\sim3X/(2R)$. Here $J\to\infty$ since $\gamma>1/2$. Eventually $A\ge RW$. The quadratic in (3) increases for $A\ge RW$, because $4JRW/V\to4$. Replacing $A$ by $RW$ gives a lower bound asymptotic to $3X^2$. The archimedean term $N\ln(4N-3)$ is $o(X^2)$ because $s\ln(sX)/(RX)\to0$. The denominator is asymptotic to $4sJ^3$. Their quotient tends to $2(c')^3/9$. Letting $c'$ increase to $c$ proves (1). More generally a set of primes and fields can use the actual first and second moments in (3), without an asymptotic estimate for the number of primes in that set.

The signed layers also minimize the degree sum among a fixed number $2J$ of distinct nonconstant integer polynomials preserving $[-2,2]$. The only such polynomials in degree $k$ are $D_k$ and $-D_k$. Indeed a monic polynomial on this interval has supremum at least two, by the $k+1$ alternating extrema of $2\cos(k\theta)$ at $x=2\cos\theta$. The unique monic minimizer is $D_k$: the leading coefficient is the linear functional given by interpolation at these $k+1$ points, with alternating nonzero weights. Equality in the triangle inequality forces the values at every point to equal those of $D_k$. Integer leading coefficient of absolute value greater than one is ruled out by the same bound after dividing by the leading coefficient. This optimality concerns the substitution degrees in the stated one-variable construction.

## When the original trace gcds are all zero

The finite estimate can pool images that first enter the prime field at different strides, even when no source trace belongs to it. For one chosen $q=p^f$ per prime, use
```math
 T_p(J,q)=\sum_{k=1}^J\deg\gcd\big(\mathop{\rm rad}(\bar Q),
                              D_k(Y)^q-D_k(Y)\big).
```
Replace $D(2Jr_{p,f},p^f)$ in (2) by $D(2T_p(J,q),q)$. Each gcd counts the source labels with output in this particular subfield at the specified stride, and each contributes both signed layers. The balancing argument only uses where the outputs lie.

Here is a criterion at varying normalized degree that allows **zero rational trace roots at every auxiliary prime**. For $s\le p\le2s$, let $M_p$ count distinct geometric source traces $u$ for which $D_h(u)\in\mathbb F_p$ for at least one $h\le b_s=\lfloor s^{1/3}\rfloor$. The stride may be chosen separately for every source trace at every prime. One gcd with the product of the $D_h(Y)^p-D_h(Y)$ counts $M_p$. If the log-weighted mean of $M_p$ is at least $(1/2-o(1))s$, then
```math
                            \liminf H\ge1/36.
```
In particular **every 25th original position** has distinct sums for all sufficiently large Salem marks satisfying this hypothesis, since $1/36>(\ln2)/25$. Put $J=3b_s$. Each qualifying root has at least three multiples of a qualifying stride among the first $J$. Composition of trace maps keeps its output in $\mathbb F_p$ at each of these multiples. Thus $2T_p(J,p)\ge6M_p$. Write $L_p=6M_p$. The weighted mean of $L_p$ is at least $(3-o(1))s$. The squared-count lower bound summed over $p$ is at least $(\sum L_p\ln p)^2/V-\sum L_p\ln p$, by (3) with the new label counts. As $V\sim3s^2/2$ and $W\sim s$, this gives $(3-o(1))s^2$ by monotonicity above the stated mean. One may discard all but $L_p$ occupied labels before balancing. The logarithmic loss in (2) is $o(s^2)$, and its denominator is asymptotic to $108s^2$, as claimed.

More generally put $`h_p(u)=\min\{h\ge1:D_h(u)\in\mathbb F_p\}`$, which is finite for every residue trace of a unit. For $X=s^\gamma$ as above and $L=o((X^2/s)^{1/3})$, the same lower bound $2c^3/9$ from (1) holds if the log-weighted dyadic mean of $`\sum_{u:\,h_p(u)\le L}1/h_p(u)`$ is at least $(c-o(1))(sX)^{1/3}$. Indeed at $J$ used in (3) each root contributes at least $\lfloor J/h_p(u)\rfloor\ge(1-L/J)J/h_p(u)$ attainable unsigned labels. This version permits each individual unpowered field gcd to vanish.

For a finite signed example take $Q_0(Y)=Y^2-Y-3$, with Salem lift $X^4-X^3-X^2-X+1$. Its trace gcd is zero at both two and seven. Modulo two, $D_5$ is zero at both source roots. Modulo seven, $D_6$ and $D_8$ are constant at both source roots. The first 80 signed strides therefore include at least $4\lfloor80/5\rfloor=64$ labels inside $\mathbb F_2$ and $4(\lfloor80/6\rfloor+\lfloor80/8\rfloor-\lfloor80/24\rfloor)=80$ inside $\mathbb F_7$. These two counts in (2) give
```math
  2(319)80(81)H\ge
     \ln\!\left(13^{160}2^{1984}7^{836}/1277^{320}\right)
             >2(319)80(81)(\ln2)/2600 .
```
Either one alone leaves this bound negative. This calculation uses only the field entries at the indicated strides; the actual real root gives a larger fraction. [The signed Salem quartic](when-powers-from-different-inverse-pairs-agree-at-large-order.md#a-prime-where-all-four-roots-have-large-order)

## Four primes each with just one trace

Take $Q=Y^3-Y^2-4Y+3$ and $B=X^3Q(X+X^{-1})$. This signed sextic is irreducible and Salem. At $p=3,5,7,19$ the trace gcd has degree exactly one. With $J=16$, equation (2) gives
```math
 51680H\ge
 \ln\!\left(\frac{257^{32}\,3^{310}5^{174}7^{116}19^{26}}{381^{96}}\right)
          >51680(\ln2)/68 .
```
With any one of those four prime terms alone, the same right side before the second inequality is negative. Thus the four one-root gcds together certify every 68th site, using only their ranks and the native discriminant. A separate real-variable certificate for this sextic retains the full weighted list. [Sextic and its real interval](full-weighted-subset-bounds-below-the-golden-ratio.md#a-signed-salem-example-inside-the-interval)

The same four gcd ranks occur at **unbounded degrees of signed irreducible polynomials** $B(X^m)$, $m=7^j$. Their trace polynomials are $Q(D_m(Y))$. On each of the four prime fields $D_m$ permutes all elements, since every trace lifts to a root of unity of order dividing $p-1$ or $p+1$, both prime to seven. Choose a positive integer $h$ inverse to $m$ modulo $p^2-1$. Then $D_hD_m$ acts as the identity on the field, where the two maps are composed. For irreducibility, $35$ is a simple root of $B$ modulo $71$ and $35^{10}\equiv45\pmod{71}$. Thus the native sextic field embeds into $\mathbb Q_{71}$ with the marked unit reducing to $35$. Every root of $T^{7^j}-35$ in the residue algebraic closure has order divisible by $7^{j+1}$. Its field degree must be divisible by $7^j$, because $v_7(71^h-1)=1+v_7(h)$. This proves irreducibility of that binomial modulo $71$ and hence of the native binomial over the sextic field. The tower degree gives the claimed irreducibility of the signed substitution.

At any original width, choose every 68th site within each congruence class modulo $m$. The selected sums are distinct within each class at the sextic root, and the first $m$ powers of a root of $B(X^m)$ are independent over the sextic field. Thus at least one in 68 of the original positions can be retained. The example uses the four-prime bound on the underlying sextic; (1) itself concerns varying normalized degrees. The required dyadic mean, or a covering bound for inputs where that mean is small, remains unproved.

```gp
b0=156/125;
if(sum(j=0,3,(2/9)^j/j!)<=b0||b0^10<=b0^7+b0^4+2||b0^9<=b0^5+2*b0^2+1,error("mask slopes"));
Q0=x^2-x-3;
if(#polrootsmod(Q0,2)||#polrootsmod(Q0,7)||poldisc(Q0)!=13,error("empty field gcds"));
dval(p,k)={my(t=Mod(x*Mod(1,p),Q0),b=t,a=2,c);for(i=1,k,c=t*b-a;a=b;b=c);a};
if(dval(2,5)!=0||dval(7,6)!=3||dval(7,8)!=1,error("entry strides"));
left=13^160; right=1277^320; d0=2*319*80*81;
if(left*max(2^1984,7^836)>=right||(left*2^1984*7^836)^2600<=right^2600*2^d0,error("two empty gcds"));
Q=x^3-x^2-4*x+3;
B=x^6-x^5-x^4+x^3-x^2-x+1;
if(B!=x^3*subst(Q,x,x+1/x)||!polisirreducible(B),error("sextic"));
if(polsturm(Q,[-2,2])!=2||subst(Q,x,2)>=0,error("signature"));
ps=[3,5,7,19]; j=16; n=96; delta=abs(poldisc(Q));
if(delta!=257||vector(4,i,#polrootsmod(Q,ps[i]))!=[1,1,1,1],error("gcds"));
v=vector(4,i,my(p=ps[i],m=32\p,u=32%p);m*((m-1)*p+2*u));
if(v!=[310,174,116,26],error("occupancies"));
if(vecmax(vector(4,i,delta^32*ps[i]^v[i]))>=381^96,error("single prime"));
z=delta^32*prod(i=1,4,ps[i]^v[i]);
if(z^68<=(381^96)^68*2^51680,error("joint bound"));
w=Mod(35,71);
if(subst(B,x,w)!=0||subst(deriv(B),x,w)==0||w^10!=45,error("local degree"));
```
