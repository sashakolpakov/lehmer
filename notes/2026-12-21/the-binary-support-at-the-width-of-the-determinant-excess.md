# The binary support at the width of the determinant excess

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$ of degree $d$. Write

~~~math
 H=\ln M(P),\qquad J=\ln(1/H),\qquad L=\ln d,\qquad \ell=\ln L.
~~~

Let $`h_b`$ denote the least positive log Mahler measure of an algebraic unit of degree at most $b$. In the power basis of $\mathbb Z[\alpha]$ put

~~~math
 S_N(P)=\ln\left|\sum_{i\lt N}\{0,\alpha^i\}\right|,\qquad
 Z_P(N)=\mathop{\mathrm{vol}}_d\left(\sum_{i\lt N}[0,1]\alpha^i\right).
~~~

Sites start at zero. All constants below are absolute. We take $H$ sufficiently small, hence $d$ sufficiently large.

## Consequences for small measures

We prove two estimates with the same error. The first holds without any condition on the other units.

~~~math
 \boxed{\begin{gathered}
 H\le c/\ell,\qquad N\ge C d L^4/\ell^3
 \\ \Longrightarrow\quad
 |S_N(P)-\ln Z_P(N)|\ll d\big(1+HL+\sqrt{HLJ}\big).
 \end{gathered}}                                                     \tag{1}
~~~

In particular the error is $O(d)$ if $HLJ\le1$. Compared with the [earlier comparison (1)](a-shorter-width-for-comparison-with-the-full-zonotope.md#a-uniform-range), the sufficient width loses one fewer factor of $\ell$, and the range of $H$ extends from $c\ell/L$ to $c/\ell$.

For arbitrary sufficiently small $H$ take

~~~math
              D_0=\max\{d,\lceil C_1 d L H^{1/3}/J\rceil\}.
~~~

Then

~~~math
 \boxed{\begin{gathered}
         H\le 2h_{D_0},\qquad N\ge C d L/H
 \\ \Longrightarrow\quad
 |S_N(P)-\ln Z_P(N)|\ll d\big(1+HL+\sqrt{HLJ}\big).
 \end{gathered}}                                                     \tag{2}
~~~

No condition on degree drops under powering is needed in either estimate. In the range $HL\ge J$ the error is $O(dH\ln d)$. In all ranges it is $O(dL H^{1/3}/J)$, since $L\gg H^{-1/3}J$ by the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md). In particular the error is $o(d\ln d)$ as $H\to0$.

If the measure gap fails, (2) applies along infinitely many strict degree records with $H\to0$. Indeed $`D_0\le d L^2`$ eventually. If every sufficiently late record failed $`H\le 2h_{D_0}`$, one could pass successively to records with $H$ more than halved and degree at most $dL^2$ at each step. After $j$ steps the log degree would be $O((j+1)^2)$ by iterating $L\mapsto L+2\ln L$, contradicting the same degree bound. Thus an inequality on ordinary binary sums at the width in (2) which contradicts the displayed volume comparison at such records would suffice for the gap. The estimate by itself gives no such contradiction. Below we also give the [error at the first width defined by the determinant](#the-first-width-defined-by-the-determinant).

## An estimate using the actual determinant

For a monic integral polynomial $R$ of degree $r$ and unit constant coefficient, write $`T_R(w)`$ for the lattice of all fitting shifts and their integral combinations in width $w$. With covolumes in the span and Euclidean coefficient norm, put

~~~math
 F_R(w)=\ln\det T_R(w),\qquad
 H_R=\ln M(R),\qquad E_R(s)=F_R(s+r)-s H_R.
~~~

Extend $`S_N,Z_R(N)`$ to the power basis of the quotient by $R$. For $R=1$ all log counts, log volumes and excesses are zero. We use $0\ln(2w/0)=0$ by continuity. We use concavity and monotonicity of $`E_R`$ starting at zero, from orthogonalizing successive shifts and Jensen's formula. Take parameters satisfying

~~~math
 \begin{gathered}
    0\lt u\le H,\qquad K=\ln(1/u)\le\kappa/H,\qquad
    B\ge K\ln K,\qquad X=dB,\qquad E_P(\lfloor X/u\rfloor)\le2X,
    \\ D=\max\{d,\lceil C_2 X u^{1/3}/K\rceil\},\qquad
    h_D\ge u/2,\qquad \sigma=1+HB+\sqrt{HBJ}.
 \end{gathered}                                                       \tag{3}
~~~

Here $\kappa>0$ is sufficiently small and $`C_2`$ sufficiently large. We prove

~~~math
      N\ge C X/u\quad\Longrightarrow\quad
           |S_N(P)-\ln Z_P(N)|\ll d\sigma.                           \tag{4}
~~~

For instance one may take $`B=K\ln K+\max(0,L-d^{-1}\ln|\mathop{\mathrm{disc}}P|)`$ for the excess condition. Indeed the [Vandermonde estimate (8)](the-radial-contribution-and-the-largest-folded-minor.md#retaining-the-radial-factors) gives

~~~math
 E_P(s)\le\tfrac d2\ln(1+s/d)
        +\tfrac12(d\ln d-\ln|\mathop{\mathrm{disc}}P|)+(d-1)H .
~~~

For (2) take $u=H$ and $B=2L$, increasing $`C_1`$ if necessary. For (1) take $`u=h_{\lceil d L^2\rceil}`$ and $B=2L$. Then $u\gg (\ell/L)^3$, so $K\le4\ell$ for large $d$ and (3) holds with $D\le dL^2$. These choices imply the claimed widths.

We first prove (4) when $P$ is not a polynomial in $T^s$ for an integer $s>1$, where $T$ denotes the polynomial variable. We remove this restriction at the end.

### Width and density estimates

We record the specific inputs from the [density formula (2) and estimate (3)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials). In turns use $`V(x)=-\ln|2\sin\pi x|`$, $`\mathcal B(v,w)=\int(V*v)\,dw`$ and the nonnegative quadratic form $\mathcal E(v)=\mathcal B(v,v)$ on bounded densities. Let $`\mu_R`$ sum the Poisson probabilities at the root arguments with radii $`\exp(-|\ln|z||)`$, using point masses at radius one. For $s/r$ large the maximum

~~~math
 \mathcal L_R(s)=
  \max_{0\le\nu\le s+r,\ \int\nu=r}
        \big(\mathcal B(\mu_R,\nu)-\tfrac12\mathcal E(\nu)\big)
               \in [E_R(s),E_R(s)+r/2]
~~~

has an optimizer with $`V*\nu_R\le V*\mu_R+\delta_R`$ and $`\mathcal L_R(s)=s\delta_R+\mathcal E(\nu_R)/2`$, where $`\delta_R\ge0`$. We use three consequences.

* If $R,W$ are coprime, then $`\mathcal B(\mu_R,\mu_W)\le (\deg R)H_W+(\deg W)H_R`$ by the folded resultant inequality.
* If $R=PG$ and $`\mathcal L_R(s),\mathcal L_P(s)\ll X`$, then $`E_G(s)\ll X`$. Indeed $`\mu_G=\mu_R-\mu_P`$. Testing with $`\nu_G`$ and applying (3) of the cited note to each term gives $`\mathcal L_G(s)\ll \sqrt{\mathcal L_G(s) X}+X`$.
* By the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error), for $w\ge s$ with $\ln(w/r)\ll\ln(s/r)$ we have $`E_R(w)\ll E_R(s)+r`$. In particular for every fixed $A$ and sufficiently small $H$,
  $`E_P(w)\ll X`$ through $w\le A (J/H)X/u$, with an implied constant independent of fixed $A$. Indeed $\ln(B/u)\ge K\ge J$.

We will use the [disjoint power bases and complementary minors estimates](a-shorter-width-for-comparison-with-the-full-zonotope.md#determinants-and-a-multiple-near-the-required-length)

~~~math
    \tfrac r2\ln\lfloor w/r\rfloor\le F_R(w),\qquad
    S_w(R)\le\ln Z_R(w)+r\ln2\le F_R(w)+O(r\ln(2w/r)).                \tag{5}
~~~

The first estimate follows by concavity of log determinant on the sum of the Gram matrices from consecutive disjoint bases, each unimodular.

## Two minimizations with different thresholds

Choose fixed constants $`A_0`$ large and $`\epsilon_0>0`$ small. Set

~~~math
         N_0=\lceil A_0 X/u\rceil,\qquad t=\epsilon_0/K,\qquad
                          v=\tfrac12\ln t+C_0
~~~

with $`C_0`$ the sufficiently large fixed constant in the [weighted Gaussian theorem](a-fixed-point-for-the-weights-at-the-square.md#the-weighted-comparison). We will take $`\kappa\le\epsilon_0`$. At a given threshold $w$ in length $j$ minimize

~~~math
                 \ln\det M+w(j-\mathop{\mathrm{rank}}M)
~~~

and choose greatest rank at ties.

First minimize over all sublattices of $`T_P(j)`$ at threshold one for $`\lceil tN_0\rceil\le j\le\lceil 2tN_0\rceil`$. Testing $`T_P(j)`$ bounds the codimension by $jH+O(X)=o(j)$. By [nesting and equality of successive codimensions](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), at some consecutive equal pair the minimizer at the lower width $m$ is $`T_Q(m)`$ for a primitive integer multiple $Q$ of $P$, with nonzero end coefficients. Indeed codimensions are nonincreasing once the minimizing spans are nonzero, and their starting value is smaller than the number of steps. Saturation holds in the ambient integer lattice because the kernel is saturated.

Put $k=\deg Q$. Jensen on the successive orthogonalized shifts, including the leading coefficient in $`H_Q`$, and the trial $P$ give

~~~math
       (1-H)(k-d)+(m-k)(H_Q-H)+E_Q(m-k)\le E_P(m-d)\ll X.           \tag{6}
~~~

Here the definition of $`E_Q`$ extends to the primitive polynomial and is nonnegative by the same Jensen bound. Thus $k\ll X$ and $`H_Q\le H+O(X/m)=o(1)`$, so $Q$ is monic up to sign with unit constant coefficient. Write $Q=PG$. The density difference estimate at $m$ gives $`E_G(m)\ll X`$ since $`E_Q(m)\ll X`$ by concavity. Also $`m H_G\ll X`$. Applying (5) to $G$ and using $\ln(m/k)\ge K/2$ yields

~~~math
                              k\ll X/K.                              \tag{7}
~~~

Here $d\le X/K$, and the estimate includes $G=1$. This use of the extra factor alone avoids a loss when $mH$ is much larger than $X$.

Now for $`N_0\le j\le 2N_0`$ minimize at threshold $v$ subject to

~~~math
                         T_Q(j)\subseteq M\subseteq T_P(j).
~~~

The minimizers still nest under padding and shifting by one. Indeed the sum and intersection of trials in the two nested intervals are trials for the larger and smaller intervals respectively, and the product of covolumes cannot increase under sum and intersection. The rank terms add exactly for either sign of $v$. Thus the sum of minimizing lattices is minimizing on the larger interval and is contained in its greatest-rank minimizer. The same argument on one interval proves uniqueness at greatest rank. Codimensions are nonincreasing and at most $k$. At an equal pair the lower width $n$ has minimizer $`T_R(n)`$ for a monic divisor $R$ of $Q$ divisible by $P$. Indeed the span contains the fitting shifts of $Q$, hence uses both endpoints, and the same equal-codimension argument applies. Saturation is again automatic.

Write $R=PA$, with $a=\deg A$, $r=d+a$ and $g=n-r$. Comparison with $P$ yields

~~~math
              E_R(g)+gH_A+(v-H)a\le E_P(n-d).                        \tag{8}
~~~

The potentially negative term has magnitude $O(X\ln K/K)$ by (7). Hence $`E_R(g)\ll X`$ and $`H_A\ll u/A_0`$, with a constant independent of fixed $`A_0`$ for sufficiently small $H$. Choose $`A_0`$ large enough that $`H_A<u/2`$. The density difference estimate gives $`E_A(n)\ll X`$. Since $a\ll X/K$ we have $a\ln(2n/a)\ll X$, by monotonicity of $x\ln(2n/x)$ in this range. Consequently (5) gives $`S_n(A)\ll X`$.

For any nontorsion irreducible factor $U$ of $A$, of degree $b$, reduction modulo $U$ gives $`S_n(U)\le S_n(A)`$. By the [uniform fourth-root bound (1)](the-second-term-in-the-fourth-root-bound.md),

~~~math
             b^{3/4} n^{1/4}(\ln(n/b))^{3/4}\ll S_n(U)\ll X .
~~~

Since $\ln(n/b)\ge K/2$, this implies $b\ll X u^{1/3}/K$. With $`C_2`$ in (3) sufficiently large this contradicts $`H_A<u/2\le h_D`$. Therefore $A$ is a product of cyclotomic polynomials, allowing repetitions.

## Prime strides when partial degree drops are possible

For a small absolute $\eta>0$ set

~~~math
           W=\eta\min\{J/H,\sqrt{BJ/H}\}.
~~~

We need $\gg W/J$ primes in $[W,2W]$ at which raising the conjugates to that power is injective. Here $\ln W\asymp J$ and $\kappa$ may be taken sufficiently small after fixing $\eta$.

Let $F=\mathbb Q(\alpha)$. For a prime $q$ with a drop let $`F_q=\mathbb Q(\alpha^q)`$ and $`e_q=[F:F_q]`$. The case $`e_q=q`$ would give the excluded substitution by equality of degrees. For $`1<e_q<q`$ the relative norm $z$ of $\alpha$ satisfies $`z^q=(\alpha^q)^{e_q}`$. Bézout gives a $`q`$th root of $\alpha^q$ inside $`F_q`$. Its quotient with $\alpha$ is a primitive $`q`$th root of unity. Thus $`F/F_q`$ is a cyclotomic extension with Galois group $`G_q`$ of order $`e_q`$ dividing $q-1$.

For two such primes the groups $`G_q,G_{q'}`$ commute elementwise. Indeed the commutator of two elements fixes all roots of unity in $F$ since the automorphisms on that cyclic group commute. It sends $\alpha$ to $\xi\alpha$ for a root of unity $\xi$. If $\xi$ has order $b>1$, iterating gives every $\xi^i\alpha$ as a conjugate. By conjugating the whole list the root set of $P$ would then be invariant under all $`b`$th roots of unity, giving a substitution. Thus the commutator fixes $\alpha$ and is trivial. For $`\tau\in G_q`$ and $`\rho\in G_{q'}`$, comparing $\tau\rho(\alpha)$ with $\rho\tau(\alpha)$ now shows that $\rho$ fixes $\tau(\alpha)/\alpha$ and conversely, since the two ratios of roots of unity have coprime orders. It follows that the groups generate a direct product. In fact a product acting trivially gives a product of roots of pairwise coprime orders equal to one, so each factor fixes $\alpha$.

Let $l$ be the product of the dropping primes in $[W,2W]$ and $e$ the product of their $`e_q`$. Then $\gcd(l,e)=1$ since no prime in the interval divides another minus one, for $W>2$. In the fixed field of the product group we have $\alpha^l$ and a relative norm $z$ with $z^l=(\alpha^l)^e$. Again by Bézout this field contains a unit $\theta$ with $\theta^l=\alpha^l$. Its degree is at most $d/e$ and its absolute logarithmic height is $H/d$, so its log measure is at most $H/e$. Since $`h_d\ge u/2`$, we have $e\le2H/u$. Hence only $O(K)$ primes are lost.

By the prime number theorem the total number is $\asymp W/J$. Both entries in

~~~math
        \frac{W}{J}=\eta\min\{1/H,\sqrt{B/(HJ)}\}
~~~

are sufficiently large multiples of $K$ after taking $\kappa$ small. Indeed $HJ\le(\kappa/K)\ln(K/\kappa)\le 2\kappa\ln K/K$ and $B\ge K\ln K$. Thus we can use a set of $`p_0\gg W/J`$ good primes. The following estimates specify which constants depend on $\eta$.

~~~math
  WH\le\eta J,\qquad WH\le\eta\sigma,\qquad
                  X/p_0\ll_\eta d\sigma.                            \tag{9}
~~~

The last bound follows by taking the larger of $BH$ and $\sqrt{BHJ}$. The minimal polynomials $`P_q`$ of $\alpha^q$ for these primes are pairwise coprime since their log measures are $qH$.

## Quantitative removal of the cyclotomic part

We show that the term from $A$ in (8) is small in the following stronger sense,

~~~math
        Y:=E_A(n)\ll d\sigma,\qquad S_n(A)\ll d\sigma,\qquad
                       F_R(n)\ge F_P(n)-O(d\sigma).                 \tag{10}
~~~

Assume $a>0$. By (5), $Y\gg a\ln(n/a)\gg aK$. We follow the [mixed energy calculation (8)–(10)](a-shorter-width-for-comparison-with-the-full-zonotope.md#a-mixed-term-at-all-the-needed-widths) keeping the cost proportional to $aWH$ separate.

For $n/3\le w\le n$ and each good prime, write $`A=\prod_j\Phi_j^{a_j}`$, $`A'_q=\prod_j\Phi_j^{a_{qj}}`$. Then

~~~math
 \begin{gathered}
 A(T)\mid A(T^q) A'_q(T^q),\qquad \deg A'_q\le a/(q-1),
 \\ E_{P_q}(w)\le E_P(2qw)+qdH\ll X,\qquad
                   E_{A'_q}(w)\ll Y/q.
 \end{gathered}
~~~

Indeed the divisibility uses the first factor for roots of order prime to $q$ and the second for the other roots. The degree bound uses $\varphi(qj)\ge(q-1)\varphi(j)$. Apply [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) at width $2w$. For $P$ only the first powered layer is nonconstant. For $A$ the second through the penultimate layers equal $`A'_q`$, since among the $q$ preimages of a primitive root of order $j$ at least $q-1$ have order $qj$. Thus $`(q-2)E_{A'_q}(w)\le E_A(2qw)\ll Y`$ by the width comparison, since $\ln(n/a)\gg K$ and $\ln q\ll J\le K$.

Take the optimizer $`\nu=\nu_P`$ at $w$. We have $`\delta_P\ll X/n\ll u`$. For the pushforward $`\rho_q`$ of $\nu$ under multiplication by $q$ in turns, the density still has cap $w+d$ and mass $d$, by averaging over preimages. The identity $`\sum_{i=0}^{q-1} V((x+i)/q)=V(x)`$ implies

~~~math
                       V*\rho_q\le V*\mu_{P_q}+q\delta_P.
~~~

Testing $`\mathcal L_{P_q}(w)`$ with $`\rho_q`$ gives $`\mathcal E(\rho_q)\ll X`$. For distinct primes the potential bounds and folded resultant give
$`\mathcal B(\rho_q,\rho_{q'})\le d(q+q')(H+\delta_P)\ll dWH`$.
By (9),

~~~math
        \mathcal E\left(p_0^{-1}\sum_q\rho_q\right)\ll_\eta d\sigma.
~~~

The cyclotomic quotient $`A(T^q)A'_q(T^q)/A(T)`$ is coprime to $P$ and has degree at most $2qa$. Its pairing with $\nu$ is at most $`2qa(H+\delta_P)`$. Hence

~~~math
      \mathcal B(\nu,\mu_A)\ge
      \mathcal B(\rho_q,\mu_A)+\mathcal B(\rho_q,\mu_{A'_q})
                                                  -O(aWH).
~~~

Replace the two root measures on the right by their optimizers at $w$, paying at most $O(dY/n)$ by their potential inequalities. Average over $q$ and use Cauchy–Schwarz with the average energy for the first term and the individual energies for the second. Since $`X/q\ll_\eta d\sigma`$, the result is

~~~math
     \mathcal B(\nu,\mu_A)\ge
                  -C_\eta\sqrt{d\sigma Y}-C(aWH+dY/n).               \tag{11}
~~~

Here and below $C$ in the last two terms is independent of small $\eta$.

Take $1\le b\le g/2$ with $\ln(b/a)\ge\tfrac14\ln(n/a)$. Set $w=g-b$. In $`\mathcal L_R(g)`$ test the sum of $`\nu_P`$ at $w$ and $`\nu_A`$ at $b$. The masses and caps add exactly. The two cross terms are $`\mathcal B(\nu_P,\mu_A)`$ and $`\mathcal B(\mu_P-\nu_P,\nu_A)`$, the latter at least $`-a\delta_P`$. The width comparison gives $`E_A(b)\gg Y`$, using $a=o(Y)$. We get

~~~math
  E_R(g)\ge E_P(w)+c_1Y-
      C_\eta\sqrt{d\sigma Y}-C(aWH+dY/n+d+a).
~~~

Absorb the square root by paying $`O_\eta(d\sigma)`$ and take $\eta$ sufficiently small to absorb $CaWH$ since $Y\gg aK$ and $WH\le\eta J$. The terms $dY/n$ and $a$ are negligible compared with $Y$. In (8) the term $(H-v)a=O(a\ln K)=o(Y)$ is absorbed too. By concavity of $`E_P`$,

~~~math
          Y\ll_\eta d\sigma+X(a+b)/n\ll_\eta d\sigma+X b/n .
~~~

Here $Xa/n\ll ua=o(Y)$ was moved to the left. First choose $b=\lfloor g\sqrt u\rfloor$, admissible since $\ln(n/a)\ge K+\ln K-O(1)$. This gives $`Y\ll_\eta d\sigma+X\sqrt u`$. If $d\sigma\ge X\sqrt u$ we are done. Otherwise $`a\ll_\eta X\sqrt u/K`$, so $`\ln(n/a)\ge(3/2)K+\ln K-O_\eta(1)`$. We may now take $b=\lfloor gu\rfloor$, giving $`Y\ll_\eta d\sigma+Xu\ll_\eta d\sigma`$.

This proves the first two estimates of (10) by (5) and $Y\gg a\ln(n/a)$. Finally use (11) at $w=g$ and test $`\mathcal L_R(g)`$ with $`\nu_P`$ at $g$ plus the constant density $a$. This gives $`E_R(g)\ge E_P(g)-O(d\sigma)`$. The difference $`E_P(n-d)-E_P(g)`$ is $O(aX/n)$ by concavity, and the linear terms in the two log determinants differ by $aH$. This proves (10).

## Recovering the binary count at the terminal width

We use the [fixed point estimate (1)–(2)](a-fixed-point-for-the-weights-at-the-square.md#the-weighted-comparison) with starting polynomial $Q$, terminal polynomial $R$, initial threshold one and terminal threshold $v$. Here are the hypotheses.

* We have $R\mid Q$. At $m$, $`T_Q(m)`$ minimizes among all sublattices of $`T_R(m)`$, since it does so among sublattices of $`T_P(m)`$. At $n$, $`T_R(n)`$ minimizes among the lattices between $`T_Q(n)`$ and $`T_R(n)`$ by the terminal minimization.
* We have $m\le 3nt$ and $`F_R(n)\le nH+O(X)\ll nt`$ by (8) since $H\le\kappa/K\le t$ and $u=o(t)$.
* Let $`\Pi_R`$ project off the span of $`T_R(n)`$. Every coordinate is an endpoint of a subinterval of length $j=\lfloor n/2\rfloor$. Projection off the fitting shifts there bounds $`\|\Pi_R e_i\|^2`$ above by $`1-\exp(-2(F_R(j)-F_R(j-1)))`$ by the endpoint Gram identity, using the unit constant coefficient at the left endpoint. By concavity, the increment is at most $`F_R(n)/(j-r)=O(t)`$.

All constants in these three assumptions can be fixed before $`\epsilon_0`$ and $\kappa$ for sufficiently small $H$. In particular the constant $`C_0`$ defining $v$ can be taken large enough independently of those two parameters.

For independent bits with arbitrary probabilities $`(1+b_i)/2`$ of one, $`|b_i|\le 1/100`$, the log probability of two independent readings agreeing modulo $R$ is at most

~~~math
                    -F_R(n)+O(r+n e^{-c_2/t}).                       \tag{12}
~~~

We spell out the change from fair bits. Use the [biased slice bound](a-shorter-width-for-comparison-with-the-full-zonotope.md#binary-sums-with-varying-means) on every turn $`|y|\le1/2`$,

~~~math
         \cos^2(\pi y)+b_i^2\sin^2(\pi y)
                    \le \exp(-0.95\pi^2 y^2-12y^4).
~~~

Thus use quadratic coefficient $0.95\pi^2$ and quartic penalty $12y^4$ in the [last step of the fixed point argument](a-fixed-point-for-the-weights-at-the-square.md#passing-to-the-collision-probability). The centered Gaussian integral on the $r$-dimensional perpendicular space changes by a factor $0.95^{-r/2}$, and there are no nonzero projected displacements since the kernel is $`T_R(n)`$ itself. The cutoff still works since $12(1/2-2/500)^4>\ln 2$. The weighted normalized integral in (13) of that proof uses $4\pi^2/5$ as before. Take $`C_0`$ large enough to make the expected weight in (12) of that proof at most $9/8$ instead of $5/4$. Indeed the excess of the expectation over one there is bounded by an absolute constant times $`(1+C_0)e^{-2C_0}`$ by its (11) and the initial interval probability. Since $`(9/8)(4\pi^2/5)<0.95\pi^2`$, Jensen at the slice minimum gives (12) here. We may now fix $`\epsilon_0>0`$ sufficiently small that $`n e^{-c_2/t}\ll X u\le d\sigma`$, since $`t=\epsilon_0/K`$ and $n\ll X/u$. Take $\kappa$ small enough for the prime count and $`\kappa\le\epsilon_0`$.

For clarity, (12) gives support volume by the [varying means argument](a-shorter-width-for-comparison-with-the-full-zonotope.md#binary-sums-with-varying-means). Take $Y$ uniform on $`\Pi_R[-1/100,1/100]^n`$ and a measurable lift $b$ to that cube, for instance the minimum norm lift on each fiber. Given $Y$ take independent signs of means $`b_i`$ and let $`W_0`$ be their projection. Conditional Shannon entropy is at least the negative log collision probability, hence at least $`F_R(n)-O(d\sigma)`$ by (12) and (10). The sign readings are an affine image of binary readings with the same cardinality. Also $`\mathbb E\|Y-W_0\|^2\le r`$ by the trace of the projection. Thus the conditional differential entropy of $Y$ given $`W_0`$ is at most $O(r)$ by the Gaussian maximum entropy bound. The differential entropy of $Y$ is $`\ln Z_R(n)-F_R(n)-r\ln 50`$, since changing orthonormal projection coordinates to the power basis has Jacobian $`\exp(F_R(n))`$ by complementary minors. Adding mutual information to the conditional Shannon entropy gives

~~~math
                           S_n(R)\ge\ln Z_R(n)-O(d\sigma).           \tag{13}
~~~

The simultaneous readings modulo $P$ and $A$ determine the reading modulo $R$ since $P,A$ are relatively prime over the rationals. For the volume, the projected cube for $P$ is the projection of that for $R$. The [central section argument](a-shorter-width-for-comparison-with-the-full-zonotope.md#returning-to-the-original-polynomial) gives

~~~math
             \ln Z_R(n)-F_R(n)\ge\ln Z_P(n)-F_P(n)-O(r).
~~~

Indeed the projection of the centered unit cube to the $r$-dimensional space has a central section parallel to the kernel of the smaller projection of volume at least $e^{-O(r)}$ by the cited bound. Over each point of half the smaller projected cube, take a lift in half the larger cube and add half the central section. Integration gives the inequality. By (10) and (13) it follows that

~~~math
   S_n(P)\ge S_n(R)-S_n(A)\ge\ln Z_P(n)-O(d\sigma).
~~~

Finally $`S_n(P)\le nH+O(X+d\ln(2n/d))=o(n)`$ by (5). The [two-endpoint transfer (1)](two-endpoint-volumes-and-the-binary-count-at-every-later-width.md#transfer-of-the-volume-ratio) preserves the lower bound up to $O(d)$ for every $N\ge n$. The other side follows from (5). This proves (4) in the absence of a pure substitution.

## Removing pure substitutions

Write $`P(T)=P_0(T^s)`$ with $s$ maximal. Then $`P_0`$ is the minimal polynomial of $\alpha^s$ of degree $d/s$ and log measure $H$. Use the same $u,B$, replacing $X$ by $X/s$. The $s$ orthogonal classes of shifts give $`E_P(sl)=sE_{P_0}(l)`$ for each integer $l\ge1$, so monotonicity gives the excess hypothesis in (3) at $`P_0`$. The degree cutoff there only decreases and $\sigma$ stays the same.

The powers $\alpha^j(\alpha^s)^i$ for $`0\le j<s`$ and $`0\le i<d/s`$ are the original power basis in permuted order. Thus binary counts and zonotope volumes split as products over the $s$ classes, each with width at least $\lfloor N/s\rfloor$. This suffices for (4) at $`P_0`$ on increasing the absolute width constant. Summing the $s$ log errors of size $O((d/s)\sigma)$ proves the general case.

## The first width defined by the determinant

The actual excess condition in (3) lets us read the ordinary binary count at a length determined by $P$, which may be shorter than $CdL/H$. Fix a sufficiently small absolute $\theta>0$ and take

~~~math
                    M=\min\{w\ge1:E_P(w)\le\theta wH\}.
~~~

Under $`H\le2h_{D_0}`$ as in (2), increasing $`C_1`$ if needed, we have

~~~math
 \boxed{\begin{gathered}
        |S_N(P)-\ln Z_P(N)|\ll
            d+M H^2+H\sqrt{d M J}\ll M H^{4/3}/J
                  \qquad(N\ge M),
                 \\ S_M(P)=(1+\theta+O(H^{1/3})) M H .
 \end{gathered}}                                                     \tag{14}
~~~

To verify the width, put $`X_*=dH^{-1/3}J`$ and $`w_*=\lfloor X_*/H\rfloor`$. The [excess in the binary support (2)](the-second-term-in-the-fourth-root-bound.md) gives $`S_{w_*}(P)\ge w_*H+c_3 X_*`$ for an absolute $`c_3>0`$. By (5) the error in passing to the determinant is $`O(dJ)=o(X_*)`$. Thus $`E_P(w_*)\ge c_3 X_*/2`$. By concavity $`E_P(w)/w`$ is nonincreasing, so $`M>w_*`$ for small fixed $\theta$. Conversely the Vandermonde bound at $\lceil 2dL/(\theta H)\rceil$ is at most $dL$ for small $H$, giving an upper bound on $M$.

With $u=H$ take $B=\theta MH/d$. We have $H^{-1/3}J\ll B\le3L$, hence $B\ge J\ln J$ and $`D\le D_0`$. By monotonicity $`E_P(\lfloor dB/H\rfloor)\le E_P(M)\le dB`$. Choose $\theta$ small enough that $CdB/H\le M$ in (4). This proves the first line of (14), using $1/B+H+\sqrt{HJ/B}\ll H^{1/3}/J$.

By the first crossing and monotonicity, $`\theta(M-1)H<E_P(M)\le\theta MH`$. Concavity now bounds the difference $`E_P(M)-E_P(M-d)`$ by $O(dH)$. The sum of absolute maximal minors is at least their Euclidean norm, so $`\ln Z_P(M)\ge F_P(M)`$. By (5) the other direction costs $O(d\ln(2M/d))=O(M H^{4/3})$, since $(J+\ln B)/B\ll H^{1/3}$. This gives the second line of (14).

## A quantitative alternative at each unit

One can also keep the width $N\ge C d L\exp(\kappa/H)$ while testing for a much larger drop in measure. Put $u=\exp(-\kappa/H)$ and take $\kappa$ as in (3). If $K=\kappa/H$ is at most $4\ell$, then $K\ln K\le 2L$ for large $d$, and $B=2L$ is admissible for the excess condition. Thus a failure of the error bound in (1) at such a width, with the absolute constants of (4), produces a nontorsion unit of log measure less than $\tfrac12\exp(-\kappa/H)$ and degree at most

~~~math
        \max\left\{d,\left\lceil C_3 dL H\exp(-\kappa/(3H))\right\rceil\right\}.
~~~

If $K>4\ell$ the conclusion of (1) already holds at this width by taking $`u=h_{\lceil dL^2\rceil}`$ instead. This alternative uses no assumption that the original unit minimizes the measure. It does not exclude a sequence of successively smaller units.
