# Counting equal products with the multiplicities of all four roots

Let $P$ be a degree-$`d`$ polynomial over $\mathbb F_2$, with $d\ge1$ and nonzero constant term. Its roots in the algebraic closure lie in a finite cyclic group $G$ of odd order. At each distinct root $z$ let $m(z)$ be its multiplicity. Extend $m$ by zero on $G$. Define the integer

```math
 J(P)=\sum_{ab=ce}\min\{m(a),m(b),m(c),m(e)\}^{3},
```

where the four positions are ordered, with repetition allowed. Another statistic uses $f(z)=m(z)^{3/4}$ and the ordinary convolution on $G$ with counting measure,

```math
 E(f)=\sum_{ab=ce} f(a)f(b)f(c)f(e)=\sum_{y\in G}|(f*f)(y)|^2.
```

The following conditions on a family of polynomials are equivalent, with constants independent of both $d$ and the splitting field.

* $J(P)\ge\eta d^3$ for some fixed $\eta>0$.
* $E(f)\ge\eta' d^3$ for some fixed $\eta'>0$.
* For some fixed $c,C>0$ there is an integer $1\le L\le Cd$ with $\deg\gcd(P,X^L-1)\ge cd$.

All three quantities use the original degree including inseparable multiplicities. In particular, for every individual $L$ and $r=\deg\gcd(P,X^L-1)$,

```math
          \frac{r^4}{9L}\le J(P)\le E(f)\le d^3,
          \qquad E(f)\ge\frac{r^4}{L}.                           \tag{1}
```

For an integral nontorsion unit mark with minimal polynomial reducing to $P$, the third condition gives a uniform positive logarithmic Mahler measure and a positive fraction of original positions with distinct subset sums. To quantify it, choose a fixed integer $v\ge2$ with $\ln v/(v-1)\le c\ln2/2$. The logarithmic measure is then at least $3c\ln2/[2C(v+1)]$. The question of forcing a positive fraction at all marks remains open. [Binomial gcd estimate](shortening-odd-prime-power-periods-in-signed-relations.md#every-factor-can-use-its-own-shorter-period) · [Selection at the original prime](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

There is also an absolute linear selection bound using all auxiliary primes at once. For a monic irreducible integral unit polynomial $F$ put $J_\ell=J(F\bmod\ell)$, with the same multiplicity formula in every characteristic. At any eligible original prime prefix marked by $F$, the largest fraction with distinct subset sums is at least $`c_*\sup_\ell J_\ell/d^3`$ for an absolute $`c_*>0`$. A bound on the valuation of one product of conjugate differences gives this result below.

## Recovering a short period from integer counts

Write $`S_j=\{z:m(z)\ge2^j\}`$ for $j\ge0$, and write $E(A)=E(\mathbf1_A)$ for a set. Summing over the possible smallest multiplicity in a quadruple gives

```math
 J(P)=\sum_{t\ge1}(t^3-(t-1)^3)E(\{z:m(z)\ge t\})
       \le 7\sum_{j\ge0} T_j,\qquad T_j=2^{3j}E(S_j).
```

The sum of the coefficients for $2^j\le t<2^{j+1}$ is at most $7\cdot2^{3j}$. Three entries determine the fourth, so $T_j^{1/3}\le2^j|S_j|$, and summing the latter gives at most $2d$. Thus $J(P)\ge\eta d^3$ implies $\max_j T_j\ge (\eta/14)^{3/2}d^3$. In the maximizing level, $2^j|S_j|$ is at least a positive fraction of $d$, and $E(S_j)$ is at least a positive fraction of $|S_j|^3$, since $2^j|S_j|\le d$.

Squaring permutes $S_j$ because conjugate roots over $\mathbb F_2$ have the same multiplicity. The inverse theorem for equal pair products on a squaring-invariant set gives an integer $u=O_\eta(|S_j|)$ that kills at least $c_\eta|S_j|$ of its members, meaning $z^u=1$. We may discard the two-part of $u$ since $G$ has odd order. For $L=2^j u$ we have $L=O_\eta(d)$, and each killed root contributes $2^j$ to the binomial gcd degree. [Finite cyclic inverse theorem](../2026-12-13/when-many-equal-pair-sums-force-a-short-common-period.md)

## Returning from the period to both energies

Factor $L=Tu$ with $u$ odd and $T=2^{v_2(L)}$. Write $`K=\{z:z^u=1\}\subseteq G`$. Then $|K|\le u$ and

```math
           r=\sum_{z\in K}\min(m(z),T)=\int_0^T n(t)\,dt,
     \qquad n(t)=|\{z\in K:m(z)\ge t\}|.
```

Every subset of $K$ with $n$ elements has at least $n^4/|K|$ equal pair products by Cauchy–Schwarz. The integral form of the integer count therefore gives $`J(P)\ge |K|^{-1}\int_0^T3t^2n(t)^4\,dt`$. Hölder's inequality bounds the fourth power of $`\int_0^T n(t)\,dt`$ by this last integral without $|K|^{-1}$, multiplied by

```math
                  \left(\int_0^T(3t^2)^{-1/3}\,dt\right)^3=9T .
```

This proves the lower bound on $J(P)$ in (1). For $E(f)$ use $f(z)\ge T^{-1/4}\min(m(z),T)$. The convolution of $f\mathbf1_K$ with itself is supported in $K$ and has total mass at least $T^{-1/2}r^2$. Cauchy–Schwarz proves $E(f)\ge r^4/(T|K|)$. Termwise comparison gives $J(P)\le E(f)$, and Young's convolution inequality gives $`E(f)\le\|f\|_{4/3}^4=d^3`$.

## A large convolution concentrates on comparable multiplicities

It remains to pass from a lower bound on $E(f)$ to a lower bound on $J(P)$. Use the disjoint sets $`B_i=\{2^i\le m<2^{i+1}\}`$ for $i\ge0$. Put $g=\sum_i 2^{3i/4}\mathbf1_{B_i}$, $M_i=2^i|B_i|$ and $V_i=2^{3i}E(B_i)$. Then $E(f)\le8E(g)$, $\sum M_i\le d$ and $\sum V_i\le J(P)$.

Expand $E(g)$ as a sum over four level indices. Fix an integer $b\ge1$. If their maximum and minimum differ by less than $b$, the scaled contribution of one ordered tuple of indices $i,j,k,l$ is at most $(V_i V_j V_k V_l)^{1/4}$. This is Fourier inversion for the mixed count followed by Hölder's inequality for the four Fourier transforms, each taken in $L^4$ with uniform measure on the character group. The arithmetic–geometric mean inequality now bounds the sum of these contributions by $(2b+1)^3\sum V_i$, since fixing one index gives at most $(2b+1)^3$ neighboring triples.

For the remaining terms sort the indices as $i\le j\le k\le l$, allowing a factor of at most 24 for their places in the ordered quadruple. Fixing the entries in the last three sets determines the first. Thus after multiplying by the level weights the count is at most

```math
      d^2M_l\,2^{-[(j-i)+(k-i)+(l-i)]/4}.
```

Indeed the three set sizes multiply to $2^{-j-k-l}M_jM_kM_l$ and $M_j,M_k\le d$. For each fixed $l$, sum over the three gaps in the displayed exponent. The largest is at least $b$. Dropping the ordering restrictions gives a geometric-series bound. Adding both parts yields

```math
 E(f)\le 8(2b+1)^3 J(P)+
           \frac{192\, 2^{-b/4}}{(1-2^{-1/4})^3}d^3 .            \tag{2}
```

For any positive lower bound on $E(f)/d^3$, a fixed $b$ makes the second term at most half this lower bound times $d^3$. This proves the remaining implication. The three-way equivalence also holds at any fixed prime characteristic $\ell$: use the $\ell$-power map in the cyclic inverse theorem and replace $2^j$ in the final period by the smallest $\ell$-power at least $2^j$. The inverse constants can depend on $\ell$.

## A linear selection bound uniform in the auxiliary prime

Let $F$ be a monic irreducible integer polynomial of a nontorsion unit, of degree $d$, with $H=\ln M(F)$. At a prime $\ell$, use the root multiplicities of $F\bmod\ell$ in the integer statistic
```math
 W_\ell(F)=\sum_{ab=ce}\frac{m(a)m(b)m(c)m(e)}
                            {\max(m(a),m(b),m(c),m(e))}.
```
Only roots are summed. Each summand is the product of the three smallest multiplicities, so $J_\ell\le W_\ell(F)\le E(m^{3/4})\le d^3$. For any period $L=Tu$ with $T$ its $\ell$-part, let $`K=\{z:z^u=1\}`$ in the residue group and $r=\deg\gcd(F\bmod\ell,X^L-1)$. On quadruples in $K$, the product of the three smallest multiplicities is at least $T^{-1}$ times the product of all four multiplicities truncated at $T$. Cauchy–Schwarz on the convolution of that truncated function restricted to $K$ gives $W_\ell(F)\ge r^4/(T|K|)\ge r^4/L$.

For every sequence with $H\to0$, uniformly over all primes,
```math
         W_\ell(F)/d^3\le 4H/\ln\ell+o(H).                         \tag{3}
```
In particular a positive normalized $J_\ell$ suffices even if the characteristic, ramification and degree all grow together.

To see the local divisibility, form the nonzero rational integer $\Delta_F$ by multiplying the nonzero differences between the ordered pair products of roots of $F$, with ordered index pairs including repetitions. Let $E_0(F)$ count the ordered quadruples of characteristic-zero roots whose products are exactly equal. Fix an embedding into the algebraic closure of the $\ell$-adic field and normalize $v(\ell)=1$. For a residue root $z$, denote by $[z]$ its Teichmüller lift, the root of unity of order prime to $\ell$ with this residue. Every root $\alpha$ above $z$ satisfies
```math
                          v(\alpha-[z])\ge 1/m(z).
```
In fact the monic product of $X-\alpha$ over the $m(z)$ roots above $z$ is fixed by inertia. Its coefficients and $[z]$ belong to the ring of integers of the maximal unramified extension, whose positive valuations are at least one. After translation by $[z]$, the polynomial reduces to $X^{m(z)}$. Each nonleading term evaluated at the positive-valuation number $\alpha-[z]$ has valuation at least one, and so does the leading term.

For a residual quadruple with $ab=ce$, the products of the corresponding Teichmüller lifts agree. Thus every nonzero native product difference among the $m(a)m(b)m(c)m(e)$ lifts has valuation at least the reciprocal of the largest multiplicity. In summing these bounds, at most $E_0(F)$ of the terms are missing, each of weight at most one. It follows that
```math
                         v_\ell(\Delta_F)\ge W_\ell(F)-E_0(F).
```

Write $F(X)=Q(X^h)$ with $h$ maximal, and put $b=\deg Q$. For $h=\ell^t h'$ with $(\ell,h')=1$, each residue root $y$ of $Q$ has $h'$ preimages $z$ under the $h$-power map, each of multiplicity $\ell^t m_Q(y)$. Each equal-product quadruple above a specified quadruple at $Q$ is determined by its first three lifts, and all such choices give a valid fourth lift. Hence $W_\ell(F)=h^3W_\ell(Q)$ and $W_\ell(F)/d^3=W_\ell(Q)/b^3$ exactly, including at primes dividing $h$. Also $\ln M(Q)=H$.

The archimedean product estimate gives $\ln|\Delta_Q|\le 4b^3 H+2E_0(Q)\ln b+b^2$. For $Q$ with maximal common exponent removed, the characteristic-zero energy bounds give $E_0(Q)/b^3=o(H)$ and $(2E_0(Q)\ln b+b^2)/b^3=o(H)$ uniformly as $H\to0$. Applying the local divisibility to $Q$ proves (3), with a uniform error since $\ln\ell\ge\ln2$. In fact the same proof gives the pooled bound
```math
  \sum_{\ell}\big(W_\ell(F)/d^3-E_0(Q)/b^3\big)_+\ln\ell
         \le4H+(2E_0(Q)\ln b+b^2)/b^3 .
```
Here $u_+=\max(0,u)$. [Archimedean product estimate and the uniform error after substitution](../2026-12-13/multiplicative-coincidences-among-residue-roots-force-binary-growth.md#a-linear-bound-on-the-original-positions)

At the original width, the usual all-signature selection bound gives a fraction at least $0.67/\lceil\ln23/(2H)\rceil$. Together with (3), the ratio of this fraction to $\sup_\ell W_\ell(F)/d^3$ has lower limit at least $1.34\ln2/(4\ln23)>0.074$ as $H\to0$. For $H$ above any fixed positive threshold the same selection bound is positive and $W_\ell(F)/d^3\le1$. This gives the absolute constant $`c_*`$ on the full range. [All-width selection theorem](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

## Adding gcd contributions from different primes

For $L\ge1$ let $S_P(L)=\sum_\ell r_{\ell,L}\ln\ell$, where $r_{\ell,L}=\deg\gcd(P\bmod\ell,X^L-1)$. Then $`S_P(L)\le\ln|\mathop{\mathrm{Res}}(P,X^L-1)|`$. Indeed the reduction of the integral multiplication matrix for $X^L-1$ on $\mathbb Z[X]/P$ has nullity $r_{\ell,L}$, so at least that many Smith factors are divisible by $\ell$. Its determinant is a nonzero integer. In particular, summing over primes is finite and each prime contributes independently.

For any distinct nonnegative exponents $e_1<\dots<e_J$ with $J\ge2$, one has the finite inequality
```math
 \sum_{i\lt j} S_P(e_j-e_i)\ \le\ \tfrac12dJ\ln J+
                    H\sum_{i\lt j}(e_j-e_i).
```
On the unit circle the modulus of $\prod_{i<j}(1-Z^{e_j-e_i})$ equals that of the Vandermonde determinant at the points $Z^{e_1},\ldots,Z^{e_J}$. Hadamard bounds it by $J^{J/2}$. Apply the maximum modulus principle to the polynomial and its reversal, then take the product over the conjugates of a root of $P$. The logarithm of the resulting integer norm is at least the sum on the left. This also permits pooling distinct periods in proportion to their occurrence as differences. [Consecutive-power Vandermonde bound](two-cyclic-resultants-bound-the-real-salem-pair.md#the-finite-gcd-test-at-any-auxiliary-prime)

For an explicit percentage, suppose some $L\le2d$ satisfies $S_P(L)\ge(d/2)\ln2$. Use $J=16$ and $e_i=(i-1)L$. Since $S_P(tL)\ge S_P(L)$ for all positive $t$, rearrangement gives
```math
 H\ge\frac{3d}{17L}\left(\tfrac12\ln2-\frac{\ln16}{15}\right)
     \ge \frac{7\ln2}{340}.
```
The selection bound gives at least $0.67a/110>0.006a$ positions with distinct subset sums, since $23^{17}<2^{77}$. Thus an aggregate of half a bit per degree at one such period guarantees **more than 0.6 percent** of all the original positions, however many primes supply those bits. Exhaustive coverage of the remaining inputs by this or another positive bound is open.

## Computing the integer statistic over the base field

Factor $P=\prod_i U_i^{a_i}$ in $\mathbb F_2[X]$. For a threshold $t$ use $Q_t=\prod_{a_i\ge t}U_i$ and $n_t=\deg Q_t$. In $\mathbb F_2[Y]$ compute

```math
       R_t(Y)=\mathop{\mathrm{Res}}_X\!\left(Q_t(X),X^{n_t}Q_t(Y/X)\right).
```

The monic polynomial $Q_t$ is squarefree. Evaluating its second resultant input at each root gives $R_t(Y)=\prod_{z,w: m(z),m(w)\ge t}(Y-zw)$. If $R_t=\prod_V V^{e_V}$ over the base field, the integer energy is exactly $\sum_V (\deg V)e_V^2$. Polynomial factorization preserves the integer exponents of inseparable factors. Computing once for each distinct value of $a_i$ gives $J(P)$ by the earlier sum over $t$.

For a check take $(X+1)^5\Phi_3^2\Phi_5$. Its degree is 13. At thresholds $1,2,3,4,5$ the energies are $199,27,1,1,1$, so $J=505$. They can independently be read in $\mathbb Z/15\mathbb Z$ from the labels $0$, $5,10$ and $3,6,9,12$ with respective multiplicities $5,2,1$.

~~~gp
levelEnergy(Q)={my(n=poldegree(Q),R=polresultant(Q,sum(j=0,n,polcoef(Q,j)*y^j*x^(n-j)),x),F=factor(R));sum(i=1,matsize(F)[1],poldegree(F[i,1])*F[i,2]^2)};
minCube(P)={my(F=factor(P),values=Set(Vec(F[,2])),v=0,J=0);for(k=1,#values,my(t=values[k],Q=prod(i=1,matsize(F)[1],if(F[i,2]>=t,F[i,1],1)));J+=(t^3-v^3)*levelEnergy(Q);v=t);J};
P=Mod(1,2)*(x+1)^5*(x^2+x+1)^2*(x^4+x^3+x^2+x+1);
a=[0,5,10,3,6,9,12]; m=[5,2,2,1,1,1,1]; levels=vector(5);
for(t=1,5,my(r=vector(15));for(i=1,7,for(j=1,7,if(min(m[i],m[j])>=t,r[1+(a[i]+a[j])%15]++)));levels[t]=r*r~);
if(levels!=[199,27,1,1,1]||minCube(P)!=505||sum(t=1,5,(t^3-(t-1)^3)*levels[t])!=505,error("multiplicity levels"));
~~~

## Gcd-one inputs where the multiplicities supply the whole count

For $e=2^h-1\ge7$ let $G_e=X^e-\sum_{i=1}^{e-1}X^i+1$. Its factor $P_e=G_e/(X+1)$ is irreducible Salem of degree $d=e-1$. Indeed $T_e=(X-1)G_e=X^e(X-2)+2X-1$ has only one exterior root $b\in(7/4,2)$ by the unit-circle Rouché argument with $t(2X-1)$, $t\to1$ from below. Reciprocity gives one interior root. Any factor omitting $b$ must be cyclotomic by its unit constant. At two $T_e$ reduces to $(X+1)^{e+1}$, so any torsion root has two-power order. At three $T_e$ reduces to $(X+1)(X^e-1)$ with $e$ odd, so this order is at most two. Also $G_e(1)=3-e$, and $-1$ is a simple root of $T_e$ by $T'_e(-1)=1-3e$. These facts give the asserted irreducibility.

The identities $2-b=(2b-1)b^{-e}$ and $\sum_{i=1}^{e-1}b^{-i}=1+b^{-e}$ hold without a parity restriction. The largest-term argument for these identities gives minimum signed relation size $e+1$, attained by $G_e$. Its occupied sites are consecutive, and it is primitive by its minimum size. Thus the gcd of spacings of primitive relations is one on every interval containing this word. For each fixed $e$ its entire signed partition occurs on unbounded eligible prime prefixes by the splitting-prime order and norm bounds since $b<2$. [Largest-term calculation and transfer](how-long-the-shortest-return-can-be-at-small-dissociated-density.md#a-gcd-one-salem-family-with-exact-shortest-length)

Over $\mathbb F_2$ the mark $P_e$ reduces to $(X+1)^d$. The unweighted equal-product count of its distinct roots is one, whereas $J(P_e)=E(f)=d^3$. The binomial with $L=2^h=d+2$ captures all $d$ degrees. Thus the distinction between the counts occurs even at gcd-one inputs with unbounded shortest relation size and unbounded degree.

At $e=7$ the six-root polynomial has $E_0(P_e)=90$, $W_2(P_e)=216$ and $v_2(\Delta_{P_e})=244$. The following exact computation obtains the last valuation from the discriminants and pairwise resultants of the distinct irreducible factors of the polynomial listing all ordered pair products.

~~~gp
for(h=3,6,my(e=2^h-1,G=x^e-sum(i=1,e-1,x^i)+1,P=G\(x+1),d=e-1);if(!polisirreducible(P)||P!=Polrev(Vec(P))||polsturm(P,[7/4,2])!=1||Mod(1,2)*P!=Mod(1,2)*(x+1)^d,error("reciprocal family")));
productDiscVal(P,l)={my(d=poldegree(P),R=polresultant(P,sum(j=0,d,polcoef(P,j)*y^j*x^(d-j)),x),F=factor(R),e0=0,w=0);for(i=1,matsize(F)[1],my(a=F[i,2],A=F[i,1]);e0+=a^2*poldegree(A);w+=a^2*valuation(poldisc(A),l);for(j=1,i-1,w+=2*a*F[j,2]*valuation(polresultant(A,F[j,1]),l)));[e0,w]};
P=(x^7-sum(i=1,6,x^i)+1)\(x+1); if(productDiscVal(P,2)!=[90,244]||244<6^3-90,error("product differences at two"));
~~~
