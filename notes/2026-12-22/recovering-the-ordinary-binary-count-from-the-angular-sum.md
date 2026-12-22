# Recovering the ordinary binary count from the angular sum

## The result in a prime cycle

Take a nontorsion algebraic unit with monic minimal polynomial $P$ of degree $d$ and log Mahler measure $H\to0$. Let $`h_d`$ be the least positive log measure of any algebraic unit through degree $d$. The main bounds below hold along any such sequence. We get an exact formula under the extra hypothesis $`H=O(h_d)`$, which includes every strict degree record. Put

~~~math
 \begin{gathered}
 Z=(9/(4H))^{1/3},\qquad L=\ln Z,\qquad
 \gamma=4^{-1/3},\qquad K=\lfloor d/(\gamma Z)\rfloor,
 \\ X=dZL,\qquad R=dZ^3 L^2,\qquad n=\lceil dZ^4 L^2\rceil .
 \end{gathered}
~~~

At any prime $p$ of bit length at least $n$ with $P(x)=0\bmod p$, let $`Y_n`$ count distinct subset sums of $1,x,\ldots,x^{n-1}$ and let $`u_n`$ be minus the natural logarithm of the probability that two independent fair subset sums agree. The result also holds at a complex root of $P$. The prime and complex partitions into equal sums need not be assumed identical.

Write $`s_j`$ for the sum of the $`j`$th powers of the roots after replacing each exterior root $\alpha$ by $1/\bar\alpha$. Use the [angular sums](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#the-lower-bound)

~~~math
 E(y)=\frac1d\sum_{1\le j\le y}\frac{|s_j|^2}{j},
 \qquad F(r)=\frac1d\sum_{j\ge1}\frac{|s_j|^2}{j}r^j,\qquad
 \mathcal A=\frac Kd F(2^{-1/K}).
~~~

**Theorem.** For either $`W_n=\ln Y_n`$ or $`W_n=u_n`$ put $`b_n=2(W_n-nH)/X`$. If $\mathcal A$ remains bounded, put $\sigma=E(d)/(ZL)$ and $\tau=E(R)/(ZL)$. Then

~~~math
 \boxed{\begin{aligned}
       \sigma&\le\tau=O(1),\qquad \sigma^2\tau\ge1-o(1),
       \\ \max\{1,\tau-\sigma+1/\sqrt\tau\}-o(1)&\le b_n\le\tau+o(1),
       \\ b_n&=\tau+o(1)\qquad\text{if }H=O(h_d).
 \end{aligned}}                                                       \tag{1}
~~~

If $\sigma^2\tau\to1$, the two bounds coincide even without a degree record. In particular this recovers the additive correction at the actual prime even if $\ln d$ is arbitrarily large compared with $ZL$. The angular cutoff satisfies $R/n\sim1/Z$.

The reverse implication also describes what happens without an angular bound. If $`b_n`$ has a finite limit $b$, then either $\mathcal A\to\infty$ or $b\ge1$ and

~~~math
 \boxed{\displaystyle
     \liminf\mathcal A\ge f\left(\max\{b/4,1/\sqrt b\}\right),\qquad
       f(v)=-\frac v\gamma\ln(1-2^{-\gamma/v}).}                       \tag{2}
~~~

The case $b=1$ requires $\liminf\mathcal A\ge f(1)=1.64932\ldots$. The smallest lower bound in (2) is $f(\gamma)=\ln2$, attained only at $b=4\gamma$. In fact, even without first assuming convergence of the correction,

~~~math
      \mathcal A\to\ln2 \quad\Longrightarrow\quad
      W_n = nH+(2\gamma+o(1))X .                                      \tag{3}
~~~

For example a limsup of $3/2$ for $\mathcal A$ gives a lower limit for $`(W_n-nH)/X`$ of at least $200/361>0.55$ since $f(19/20)>3/2$. At a complex root, [preservation of the earlier support](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) carries each of these lower bounds on the support correction to every later width, with a loss at most $d\ln64=o(X)$.

## Passing from a Fourier cutoff to the shift determinant

For a monic unit polynomial $B$ of degree $b$ let $`D_B(w)`$ be the log volume of the first $w$ coefficient shifts, $`H_B=\ln M(B)`$ and $`J_B(w)=D_B(w)-wH_B`$. We first prove independently of $`H=O(h_d)`$ that

~~~math
      E(K)=O(Z)\quad\Longrightarrow\quad
           2J_P(n)=dE(R)+o(X),\qquad E(R)=O(ZL).                      \tag{4}
~~~

The assumption follows from bounded $\mathcal A$ since $E(K)\le2F(2^{-1/K})$. The issue in (4) is that smoothing the entire root measure to frequency $R$ need not respect a prescribed bound on the density.

Let $\mu$ be the probability obtained by averaging the Poisson probabilities at the folded roots, using atoms at boundary roots. Thus $m=d\mu$ has Fourier coefficients $`s_j`$ at positive indices by conjugation symmetry. For a positive submeasure $\lambda\le\mu$ set

~~~math
          V_\lambda(y)=\sum_{j\in\mathbb Z}
                      (1-|j|/y)_+|\widehat\lambda(j)|^2 .
~~~

By the [triangular estimates (5)](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#recovering-local-mass-from-a-long-sum) we have $`V_\mu(K)=O(1)`$ and $E(R)=O(ZL)$. For $y\ge K$ one has $`V_\lambda(y)\le(1+y/K)V_\lambda(K)`$. By [the small-set estimate (13)](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#small-exceptional-sets-cannot-supply-the-pairs), if $\lambda$ has mass $o(1)$ then $`V_\lambda(K)=o(1)`$. In particular, by summing dyadic bands and using the triangle at twice each upper endpoint,

~~~math
 \begin{aligned}
    \sum_{U\lt j\le 2U}\frac{|s_j|^2}{j}&=O(dZ) &&(U\ge K),
    \\ \sum_{K\lt j\le R}\frac{|d\widehat\lambda(j)|^2}{j}&=o(X)
                                  &&(\lambda\le\mu,\ \int d\lambda=o(1)).
 \end{aligned}                                                       \tag{5}
~~~

Use the kernel $`V(y)=-\ln|2\sin\pi y|`$ on the circle in turns, with pairing $`\mathcal B(a,b)=\int(V*a)\,db`$ and energy $`\mathcal E(a)=\sum_{j\ge1}|\widehat a(j)|^2/j`$. The [bounded density formula and width estimates (3)](../2026-12-21/ordinary-binary-sums-at-the-scalar-maximum-without-a-next-degree-hypothesis.md#a-volume-estimate-with-all-the-extra-factors-present) supply the maximizing density $\nu$ of mass $d$ between zero and $n+d$ with

~~~math
 \begin{aligned}
     J_P(n)&\le\mathcal B(m,\nu)-\tfrac12\mathcal E(\nu)
               =n\delta+\tfrac12\mathcal E(\nu)\le J_P(n)+d/2,
       \\ h&=V*(m-\nu)+\delta\ge0,\qquad
            \int h=\delta,\qquad
            n\delta\ll\frac{J_P(n)+d}{\ln(n/d)} .
 \end{aligned}                                                       \tag{6}
~~~

The tail beyond $R$ in the pairing is at most

~~~math
     \left(\sum_{j>R}\frac{|s_j|^2}{j^2}\right)^{1/2}
        \|\nu\|_2\ll\sqrt{(dZ/R)d(n+d)}=O(dZ)
~~~

by (5). Completing squares below $R$ gives $`2J_P(n)\le dE(R)+O(dZ)`$. In particular $\mathcal E(\nu)=O(X)$ and $n\delta=O(dZ)$.

### Removing rare high densities

Partition into $K$ equal arcs with masses $`p_i`$ under $\mu$. Then $`\sum p_i^2\ll1/K`$ by integrating the Fejér kernel of order $\lfloor K/2\rfloor$ against pairs in the same arc. Delete all arcs with $`p_i>\sqrt L/K`$. The deleted measure $\lambda$ has mass $O(1/\sqrt L)$, so (5) applies. Let $m'=d(\mu-\lambda)$ and write $`I_a`$ for the Fejér kernel of integer order $a$.

Put $T=\lfloor R/L\rfloor$. For $a=K,T$,

~~~math
       0\le I_a*m'\ll d a\sqrt L/K\ll n .
~~~

Indeed a neighborhood of length $2/K$ meets at most four arcs and $`I_a\le a`$. At distances between $l/K$ and $(l+1)/K$ use $`I_a\ll K^2/(a l^2)`$ and sum for $l\ge1$. For the final estimate use $dT/K=O(n/L)$. Thus $`g=(I_T-I_K)*m'`$ has zero integral, absolute value $O(n)$, and

~~~math
                    |\mathcal B(m-\nu,g)|
                         =\left|\int h g\right|=O(dZ).               \tag{7}
~~~

For $j\le K$ the multiplier of $g$ on $m'$ is at most $j/K$. These modes contribute $O(d^2/K)=O(dZ)$ to $\mathcal E(g)$ since $`V_{\mu-\lambda}(2K)=O(1)`$ by positivity of the Fejér kernel. On $`K<j\le T`$, replacing $m'$ by $m$ in $g$ has error of energy $o(X)$ by (5). Removing the multiplier $1-j/T$ there costs energy $O(dZ)$ by summing the first bound of (5) with weights $(j/T)^2$. The bands from $T$ to $R$ carry $O(dZ\ln L)=o(X)$, and the part below $K$ carries $O(dZ)$ by hypothesis. Consequently the difference of $g$ from the Fourier truncation of $m$ through $R$ has energy $o(X)$. Since $g$ has no higher modes, Cauchy–Schwarz gives

~~~math
          \mathcal E(g)=dE(R)+o(X),\qquad
          \mathcal B(m,g)=dE(R)+o(X).
~~~

Now $\mathcal E(\nu)\ge2\mathcal B(\nu,g)-\mathcal E(g)$, so (7) gives $\mathcal E(\nu)\ge dE(R)-o(X)$. This proves (4) by (6).

## What the binary collision count detects

We show that $`J_P(n)=O(X)`$ and $`H=O(h_d)`$ suffice for

~~~math
                  W_n=nH+J_P(n)+o(X)                                 \tag{8}
~~~

for either count. This step uses no angular bounds. First, the [projection volume bound](../2026-12-21/linear-binary-averages-at-a-degree-record.md#returning-to-the-two-finite-counts) gives, for any monic unit polynomial $B$ of degree $`b<w`$,

~~~math
       \ln|\{\text{binary remainders modulo }B\text{ at length }w\}|
              \le wH_B+J_B(w)+O(b\ln(2w/b)).                        \tag{9}
~~~

Indeed project off the fitting shifts of $B$. The first $b$ projected coordinate vectors give a basis cell of volume $`e^{-D_B(w-b)}`$ by complementary minors and monic division. Its translates at the distinct projected words have disjoint interiors in the projection of $[0,2]^w$, whose volume is at most $2^b\binom wb^{1/2}$ by the zonotope formula and Cauchy–Binet. This proves (9) by monotonicity. Reduction can only decrease the support, so

~~~math
                  u_n\le\ln Y_n\le nH+J_P(n)+o(X)=o(n).
~~~

At a prime the order of $x$ is at least $n$. Otherwise $p$ divides the nonzero norm of $\alpha^j-1$ for some $`j<n`$ and a root $\alpha$ of $P$, but the absolute norm is at most $`2^d e^{nH}<p`$.

### The common factor at the original prime

We use the [collision projection proof (10)–(11)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#keeping-the-collision-error-below-the-second-term) with $`h_0=H`$. In its notation $`L_0=\ln(1/H)\sim3L`$, $`X_0\asymp X`$, $`nH/X_0\asymp L_0`$, so (10) there holds. The conclusion is a monic unit polynomial $G$, divisible by $P$, with $D=\deg G$ satisfying

~~~math
 \begin{aligned}
   DL&=O(X),\qquad J_G(n)=O(X),
       \\ u_n&\ge nH_G+J_G(n)-o(X),\qquad H_G-H=O(H/L).
 \end{aligned} \tag{10}
~~~

Here is the verification for the prime case, where divisibility must be proved. As in the [prime and integer projection argument (3)–(5)](../2026-12-21/the-quadratic-collision-exponent-to-within-one-integer.md#two-thresholds-after-projection), the early polynomial has degree $`d'\ll u_n/\ln(n/u_n)`$. Use the single projected threshold $`-\ln L_0`$. At the last rank tie $j,j+1$ the lifted lattice at $j$ has codimension $D\le d'$, $n-j\le D+1$, and log covolume at most $`48u_n+O(d'\ln L_0)=o(n)`$. It is primitive in the prime kernel, so its saturation index divides $p$ and is less than $p$ by the volume bound. Thus the consecutive-shift argument gives the full fitting shifts of $G$ at $j$, with $G(x)=0\bmod p$.

If $G$ and $P$ were coprime, their resultant would be divisible by $p$. But $j\ge D+d$ eventually, and the [shift index inequality (8)](../2026-12-21/an-explicit-fourth-root-constant-at-every-degree.md#a-volume-bound-allowing-extra-factors) gives

~~~math
       \ln|\mathop{\mathrm{Res}}(G,P)|
            \le D_G(j-D)+D_P(j-d)=o(n).
~~~

This contradicts $\ln p\ge(n-1)\ln2$. Thus $P\mid G$ in both models. The projected Gaussian estimate in the collision proof now gives $`u_n\ge nH_G+J_G(n)-O(D\ln L_0)-o(X/L_0)`$. The disjoint block estimate there gives $`J_G(n)\ge DL_0/2-O(D\ln L_0)-o(X/L_0)`$. Use $`H_G\ge H`$ and $`u_n\le nH+O(X)`$ to obtain (10).

### A consequence with no degree-record assumption

So far (10) uses only $`J_P(n)=O(X)`$. Write $`u_n^{\mathbb C}`$ for the collision entropy at a complex root. At the original prime,

~~~math
        u_n^{\mathbb C}-o(X)\le u_n\le u_n^{\mathbb C},
        \qquad 2(u_n-nH)/X\ge1-o(1).                                \tag{11}
~~~

Indeed the remainders modulo $G$ determine the complex reading since $P\mid G$. The [Shannon entropy estimate (5)](../2026-12-21/trading-long-runs-for-ordinary-binary-subset-sums.md#reading-the-binary-words-on-the-dual-lattice) bounds their entropy by $`D_G(n-D)+O(D)`$. To see this directly, project the fair binary word off the fitting shifts. The projected integer lattice has covolume $`e^{-D_G(n-D)}`$ and its dual is a rank $D$ sublattice of the integer lattice. The Gaussian sum of the dual with weights $`e^{-\pi\|z\|^2}`$ is at most $`(\sum_{j\in\mathbb Z}e^{-\pi j^2})^D`$ by projection onto $D$ independent coordinates. Poisson summation bounds the Gaussian sum on the projected lattice about the mean by $`e^{D_G(n-D)+O(D)}`$. Compare the projected distribution to this normalized Gaussian by nonnegativity of relative entropy. Its expected squared distance from the mean is $D/4$, giving the stated Shannon bound. Since collision entropy is at most Shannon entropy, (10) gives the first comparison. The other direction follows by reduction.

For the last assertion of (11), the [complex collision estimate (12) and its pure-substitution case](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#optimizing-and-passing-to-later-widths) give $`u_n^{\mathbb C}\ge nH+(1/2-o(1))X`$. In the notation there, $`nH/X_0\sim (9/4)^{4/3}L/3`$ is between $`c_*/3`$ and $`2L_0`$, and $`c_*X_0\sim X/2`$.

### Excluding every further nontorsion factor at a degree record

Assume now $`H=O(h_d)`$. Put $B=G/P$. Since the centered log modulus of $B$ is the difference of those for $G,P$, the [signed sum estimate after (4)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) gives $`J_B(n)=O(X)`$. We have $`H_B=O(H/L)`$ and $\deg B=O(dZ)$.

If $B$ has a nontorsion factor, any root $\beta$ of that factor has degree $b>d$, because $`H_B=o(h_d)`$. Take

~~~math
                      w=\lfloor dZ^4 L^{3/2}\rfloor .
~~~

Then $`w<n`$, $`wH_B=o(X)`$, and the degree error in (9) is $O(X)$ since $\deg B\ll dZ$. The support at $\beta$ is bounded by the number of remainders modulo $B$. By (9) and monotonicity of $`J_B`$, its log is $O(X)$. Yet the [degree-uniform fourth root bound (1)](../2026-12-21/an-explicit-fourth-root-constant-at-every-degree.md) gives a lower bound

~~~math
        \gg b^{3/4}w^{1/4}(\ln(w/b))^{3/4}
                \gg d Z L^{9/8}=X L^{1/8}.
~~~

Here $`d<b\ll dZ`$ ensures $\ln(w/b)\gg L$. This contradiction leaves $B$ cyclotomic, possibly constant. The intermediate width has room to force the growing factor $L^{1/8}$ while the extra measure costs $o(X)$.

### The remaining cyclotomic factor costs only a lower order error

We give details because pure substitutions can affect every prime used in an average. For any unit polynomial $U$ write $`m_U`$ for its folded measure of mass $\deg U$. We need

~~~math
                 \mathcal B(\nu,m_B)\ge-o(X).                        \tag{12}
~~~

In fact the test $\nu+\deg B$ in (6) for $G=PB$ then gives $`J_G(n)\ge J_P(n)-o(X)`$ since constant densities pair to zero and $D=o(X)$. This and (10) prove (8).

Remove a maximal substitution $`P(T)=P_0(T^a)`$. Write $`d_0=d/a`$ and $`X_0'=X/a`$. By averaging over translations by $1/a$ we may choose the optimizer $\nu$ invariant under them. Thus $`\nu(y)=a\nu_0(ay)`$ with $`\nu_0`$ of mass $`d_0`$. Write $C$ for the polynomial whose roots are the $`a`$th powers of the roots of $B$, with multiplicities added. The Fourier coefficients give

~~~math
     \mathcal E(\nu_0)=O(X_0'),\qquad
     V*\nu_0\le V*m_{P_0}+\delta,\qquad
     \mathcal B(\nu,m_B)=\mathcal B(\nu_0,m_C).
~~~

Indeed $`V*\nu(y)=(V*\nu_0)(ay)`$, and likewise for $`P,P_0`$. The [pushforward estimate (6)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#removing-any-number-of-full-substitutions-at-once) gives $`J_C(n)\ll aX`$. We have $\delta=O(X/n)=O(H)$.

For primes $Z\le q\le2Z$, let $`\rho_q`$ be the push of $`\nu_0`$ by multiplication by $q$. Let $`P_q^*`$ be the minimal polynomial after powering a root of $`P_0`$ by $q$, and $`e_q=d_0/\deg P_q^*`$. Then $`e_q=O(1)`$. Indeed $`e_q=q`$ is excluded by maximality of the substitution. For $`e_q<q`$ write a fiber as $z\zeta^j$ for $`e_q`$ distinct labels modulo $q$, with $\zeta$ primitive. Taking the mean label in the field of $q$ elements commutes with affine relabeling, so the corresponding points form a Galois-invariant set of $`d_0/e_q`$ units of total log measure $`H/e_q`$. They are nontorsion since their $`q`$th powers are. Hence $`H/e_q\ge h_d`$ as claimed.

We check the estimates

~~~math
       \mathcal E(\rho_q)=O(X_0'),\qquad
       \mathcal B(\rho_q,\rho_r)\le C d_0 Z H
                       \quad(q\ne r).                               \tag{13}
~~~

Pushing the potential comparison gives $`V*\rho_q\le V*m_{(P_q^*)^{e_q}}+q\delta`$. For distinct primes the two powered lists have distinct positive heights, so the [folded resultant bound (8)](../2026-12-21/linear-binary-averages-at-a-degree-record.md#a-lower-bound-for-the-finite-excess) and the two potential errors give the second inequality. For the first take $s=\lceil n/a\rceil$. The density $`\rho_q/e_q`$ is admissible for $`P_q^*`$ at $s$ since pushing preserves the bound on the density by averaging the preimages. Thus

~~~math
   \tfrac12\mathcal E(\rho_q)
      \le e_q^2(J_{P_q^*}(s)+d_0/2)+d_0 q\delta .
~~~

The shifts in each residue class give $`a J_{P_0}(\lfloor n/a\rfloor)\le J_P(n)`$. Hence $`J_{P_0}(s)=O(X_0')`$ by subadditivity. The [interleaving bound (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) gives $`J_{P_q^*}(s)\le J_{P_0}(2qs)+d_0 qH=O(X_0')`$ by the width estimate linked at (6), since $`\ln q=O(\ln(s/d_0))`$. This proves (13).

Follow the [cyclotomic comparison](../2026-12-21/linear-binary-averages-at-a-degree-record.md#removing-the-cyclotomic-part-at-the-required-scale). Write $`C=\prod_l\Phi_l^{b_l}`$ and $`C'_q=\prod_l\Phi_l^{b_{ql}}`$. Then $C$ divides $`C(T^q)C'_q(T^q)`$, $`\deg C'_q\le D/(q-1)`$, and the $q-2$ interior powered layers all equal $`C'_q`$. Hence $`(q-2)J_{C'_q}(n)\le J_C(2qn)=O(aX)`$ by interleaving and width comparison. The quotient is cyclotomic of degree $O(qD)$, so its pairing with $`\nu_0`$ is at most $O(qD(H+\delta))=o(X)$ by the resultant bound. Consequently

~~~math
     \mathcal B(\nu_0,m_C)
        \ge \mathcal B(\rho_q,m_C)+
                  \mathcal B(\rho_q,m_{C'_q})-o(X).
~~~

Use the optimizing densities at $n$ for $`C,C'_q`$ on the right. Their energies are $O(aX),O(aX/q)$ respectively and the replacement in the lower bound costs $`O(d_0 aX/n)=o(X)`$ by (6). The second pairing costs $O(X/\sqrt q)$ by Cauchy–Schwarz. For the first pairing, the average of $`\rho_q`$ over the primes has energy $`o(X_0')`$ by (13) since the number of primes tends to infinity. Its pairing with the optimizer for $C$ is therefore $o(X)$ in absolute value. This proves (12).

## The lower bound without a degree record

We prove a little more than (1). Assume only $`J_P(n)=O(X)`$. Put

~~~math
       t=\frac{2J_P(n)}X,\qquad
       s=\min\left(t,\frac{dE(d)}X\right).
~~~

Then uniformly in the readings in the theorem,

~~~math
     \boxed{\displaystyle
       s^2t\ge 1-o(1),\qquad
       \max\{1,t-s+1/\sqrt t\}-o(1)\le b_n\le t+o(1).}              \tag{14}
~~~

We have already proved the upper bound and the lower bound of one in (9)–(11), so $t\ge1-o(1)$. For the rest, (11) lets us work at a complex root. First assume $P$ has no pure substitution. Take $G=PB$ from (10), and set $l=\deg B$. As in the argument after (11), the signed sum estimate gives $`J_B(n)=O(X)`$ without a measure hypothesis at smaller degrees. In particular

~~~math
            l=O(dZ),\qquad H_B=O(H/L).
~~~

Let $`\nu_P,\nu_B`$ be the optimizing densities from (6) at width $\lfloor n/2\rfloor$, with potential errors $`\delta_P,\delta_B=O(dZ/n)`$. Their energies are $O(X)$. Use zero for the constant factor. Testing $`\nu_P+\nu_B`$ for $G$ gives

~~~math
       J_G(n)\ge J_P(n)+\tfrac12\mathcal E(\nu_B)
                      +\mathcal B(m_P,\nu_B)-o(X).                  \tag{15}
~~~

Indeed the sum is admissible, the other cross term $`\mathcal B(m_B-\nu_B,\nu_P)`$ is at least $`-d\delta_B`$, and changing the width for $P$ costs $o(X)$ by the [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). It remains to control a potentially negative pairing in (15).

### Energy forced by the extra roots above the long cutoff

Set $T=\lceil dZ\rceil$. We claim

~~~math
              \sum_{j>T}\frac{|\widehat{\nu_B}(j)|^2}{j}
                                 \ge 3lL-o(X).                       \tag{16}
~~~

The smoothing in the density formula could in principle obscure each individual root. We first recover almost all of their mass within a specified distance, counting with multiplicity.

Let $\omega$ put a unit atom at each root direction of $B$ and let $`P_a`$ denote the Poisson kernel with coefficients $`e^{-a|j|}`$. For $a=L^2/n$,

~~~math
        \|P_a*(\omega-\nu_B)\|_1
            \ll (H_B+\delta_B)/a=o(dZ).
~~~

In fact $`\|\partial_a P_a\|_1\ll 1/a`$ from $`P_a(y)=\sinh a/(\cosh a-\cos(2\pi y))`$. Passing from $\omega$ to $`m_B`$ costs $`O(H_B/a)`$ since the added parameters sum to $`2H_B`$. By (6), $`P_a*(m_B-\nu_B)=-2(\partial_a P_a)*h_B`$ where $`\|h_B\|_1=\delta_B`$. This proves the estimate.

The two smoothed measures have a common part of mass $l-o(dZ)$. For a point from this common part take the two conditional distributions of its source before smoothing. This couples submeasures of $\omega$ and $`\nu_B`$. Each displacement exceeds $La$ on mass $O(l/L)$ by the Poisson tail estimate. Discard those pairs. The remaining submeasure of $`\nu_B`$ splits among the individual root labels into pieces of mass $`p_i\le1`$ supported within $2La$ of the respective labels, with $`\sum_i p_i^2\ge l-o(dZ)`$ since $`\sum_i(1-p_i)=o(dZ)`$.

For $T L^3\le U\le n/L^4$, positivity of the Fejér kernel and its value $(1-o(1))U$ at distances at most $4La$ give

~~~math
       l^2+2\sum_{j\ge1}(1-j/U)_+|\widehat{\nu_B}(j)|^2
                                    \ge U(l-o(dZ)).
~~~

Use the integer part of $U$ and monotonicity for nonintegral $U$. Integrate with $dU/U^2$. The modes through $T$, including zero, contribute $O((l^2+TX)/(TL^3))=o(X)$. Each higher mode has weight at most $`2\int_j^\infty(1-j/U)\,dU/U^2=1/j`$. The logarithmic length is $3L-O(\ln L)$, proving (16).

### The powered polynomials at their own widths

Use the [minorant weights and auxiliary polynomials (2), (5)](../2026-12-18/two-angular-cutoffs-for-the-correlations-between-distinct-powers.md#the-forced-correlations). For each odd prime $q\le c Z^2L$, $c>0$ fixed, let $`P_j`$ be the minimal polynomial after raising a root of $P$ to power $j$, and put $`e=d/\deg P_q`$. Set

~~~math
 (U_q,h_q)=
 \begin{cases}
     (P_q,1)& e=1,
     \\ (P_{q^2}(T^q),q/e)& e>1 .
 \end{cases}
~~~

Here $T$ inside a polynomial is a formal variable. These lists are pairwise disjoint and disjoint from $P$. They have degree $`d h_q`$, log measure $`h_q qH`$ and $`\ln|\mathop{\mathrm{Res}}(P,U_q)|\ge d h_q\ln q`$. They are also coprime to $B$. In the second case every root of $`U_q`$ generates a field containing a conjugate of the field of a root of $`P_{q^2}`$, which has degree $d/e$ by the prime square lemma at the link. Its absolute logarithmic height is $qH/d$, so its minimal polynomial has log measure at least $qH/e\ge H$. This lower bound of $H$ holds in the first case too, whereas $`H_B=o(H)`$.

Take $w=\lceil d Z^2L^4\rceil$ and let $`\rho_q`$ be the optimizer for $`U_q`$ at width $w$, divided by $`h_q`$. Its mass is $d$. We claim

~~~math
      \mathcal E(\rho_q)\le 2J_P(n)+o(X),\qquad
      V*\rho_q\le V*m_{U_q}/h_q+\epsilon_q,\quad
                  \epsilon_q=O(1/(ZL^2)).                            \tag{17}
~~~

Indeed $`w/(dh_q)\gg L^3`$. With $`h=h_q`$ the [interleaving inequality (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) gives, if $e=1$, $`J_{U_q}(w)\le J_P(2qw)+dqH`$. If $e>1$, set $r=\lceil w/q\rceil\gg dL^3$. The $q$ residue classes, then interleaving twice, give

~~~math
 \begin{aligned}
  J_{U_q}(w)&\le qJ_{P_{q^2}}(r)
            \\ &\le qJ_{P_q}(2qr)+d q^3 H/e^2
            \\ &\le hJ_P(4q^2r)+d h^2(q+1)H .
 \end{aligned}
~~~

For the second line the first powered layer of $`P_q`$ is $`P_{q^2}`$, of degree $d/e$ and measure logarithm $q^2H/e$. For the last line $P$ has $e$ equal powered layers $`P_q`$. All final widths for $P$ are $O(n L^3)$, so the width comparison bounds their excess by $`J_P(n)+o(X)`$. Apply (6), using $`\epsilon_q\le (J_{U_q}(w)+dh/2)/(wh)`$ and $h(q+1)H=O(ZL^2)$, to get (17).

### How much cancellation is possible below the cutoff

For a measure $\lambda$ put $`v_T(\lambda)_j=\widehat\lambda(j)\sqrt{w_j(T)/(dj)}`$ for $j\ge1$, with $`w_j(T)`$ the [finite Fourier minorant weights](../2026-12-18/rotated-self-resultants-and-the-small-prime-divisors-of-angular-frequencies.md#a-finite-fourier-minorant-with-nonnegative-coefficients). They lie in $[0,1]$, increase with the cutoff and vanish for $j\ge T$. Use real parts of Hermitian pairings. Take $`\lambda=m_P`$ if $dE(d)/X\le t$ and $`\lambda=\nu_P`$ otherwise. Use

~~~math
      z_j=\frac{w_j(d)\widehat\lambda(j)}{\sqrt{d j w_j(T)}}
                       \quad (1\le j\lt d),\qquad
      y=v_T(\nu_B),\qquad u_q=v_T(\rho_q)
~~~

with $z$ zero elsewhere. In particular $`\|z\|^2\le (s+o(1))ZL`$ by (6). By the pointwise minorant at $d$,

~~~math
      \mathcal B(m_P,\nu_B)\ge d\langle z,y\rangle
                                    -l\ln2-l\delta_P .               \tag{18}
~~~

Indeed $`\mathcal B(m_P-\nu_P,\nu_B)\ge-l\delta_P`$. Pairing any two positive measures with the weights at cutoff $M$ gives at most their potential pairing plus the product of their masses times $(\ln2)/M$, before division by $d$.

Integrating this upper estimate, replacing the optimized potentials by their bounds in (6), (17) in turn, then applying the folded resultant inequality, gives for different primes $p,q$

~~~math
 \begin{aligned}
  \langle z,u_q\rangle
     &\le (q+1)H-\ln q+\ln2+\delta_P+\epsilon_q,
  \\ \langle u_p,u_q\rangle
     &\le (p+q)H+d(\ln2)/T+\epsilon_p+\epsilon_q,
  \\ \langle y,u_q\rangle
     &\le (l/d)(qH+\epsilon_q)+H_B+\delta_B+l(\ln2)/T .
 \end{aligned}                                                       \tag{19}
~~~

The first line uses cutoff $d$ and the other two use $T$. For example in the last line the two replacements cost $`l\epsilon_q+d\delta_B`$ before normalization. No sign assumption on the pairings is needed.

Pass to a subsequence on which $s,t$ converge, using the same letters for the limits in the next calculation. Take $c=4\sqrt t/3$, $`\eta_q=(1-q/(c Z^2 L))_+/Z`$ and $`v=\sum_q\eta_q u_q`$. By (17), (19) and the [prime sums at the two widths](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#arithmetic-input-at-two-widths),

~~~math
 \begin{aligned}
  -\langle z,v\rangle&\ge (c/2-o(1))ZL,
       \\ \|v\|^2&\le (ct/6+3c^3/32+o(1))ZL,
  \\ d\langle y,v\rangle&\le (3c^2/16)lL+o(X).
 \end{aligned}
~~~

Indeed $`\sum\eta_q\sim cZ/4`$, $`\sum\eta_q^2\sim c/6`$, $`\sum\eta_q\ln q\sim cZL/2`$ and $`H\sum q\eta_q\sim 3c^2L/16`$. The errors involving $d/T$ in the second line and $l/T$ in the third cost $O(Z)$ and $O(l)$ respectively in the displayed units.

Put $a=2/(c\sqrt t)$. Completing squares gives

~~~math
    \|z+a v\|^2\le(s-1/\sqrt t+o(1))ZL,\qquad
        ad\langle y,v\rangle\le lL/2+o(X).
~~~

This proves $s^2t\ge1$. By (16), (18) and the support of $y$,

~~~math
 \begin{aligned}
  \tfrac12\mathcal E(\nu_B)+\mathcal B(m_P,\nu_B)
    &\ge \tfrac d2\|y\|^2+d\langle z+a v,y\rangle
                         +lL-o(X)
    \\ &\ge -\tfrac12(s-1/\sqrt t)X+lL-o(X).
 \end{aligned}
~~~

Thus (15) and (10) give (14) even with the extra term $2lL/X$ on the lower bound $t-s+1/\sqrt t$. In particular, at equality $s^2t=1$ the degree of the extra factor is $o(dZ)$.

For a maximal pure substitution $`P(T)=P_0(T^a)`$ the complex collision entropy splits additively over the $a$ independent residue classes because the first $a$ powers are linearly independent over the field of the $`a`$th power. The log measure is unchanged, $d$ and $X$ divide by $a$, and $`E_P(d)=E_{P_0}(d/a)`$ by summing over the $`a`$th roots. The shift excess also splits over the same class lengths, by orthogonality. These lengths differ by at most one and the proof applies at either rounding of the reduced width. The two excesses differ by $o(X/a)$ by concavity and their sum with multiplicities is $O(X)$. Hence the reduced parameters $s,t$ agree with the original ones up to $o(1)$. Adding the collision bounds and using (11) gives (14) for the stated readings.

## What a small discriminant defect forces

There is an explicit form of (14) using only angular data. By the [formula for crowded arcs](the-angular-correction-from-crowded-arcs.md#the-formula) we can test $`J_P(n)=O(X)`$ by testing $`dE(R)-C_R=O(X)`$ and then use $`t=(dE(R)-C_R)/X+o(1)`$, with

~~~math
         C_R=\int_{1/R}^{1/2}\int
             (m_P(B_r(x))-4(n+d)r)_+\,dm_P(x)\,\frac{dr}{r}.
~~~

Here $`B_r(x)`$ is the arc of radius $r$ in turns. This version allows unbounded $\mathcal A$.

For example let $`\Delta=\ln d-\ln|\mathop{\mathrm{disc}}P|/d`$. If $\Delta/(ZL)\to1$, the [two discriminant bounds](the-angular-correction-from-crowded-arcs.md#two-bounds-from-the-discriminant) give $t\le1+o(1)$ and $\tau\le1+o(1)$. Equation (14) forces

~~~math
        \sigma,\ \tau,\ b_n\ \longrightarrow 1,\qquad C_R=o(X).
~~~

Here we used $s\le\sigma\le\tau$ and the correction formula. Thus at every stated reading $`W_n=nH+(1/2+o(1))X`$ and (2) below gives $\liminf\mathcal A\ge f(1)$. The [close-pair bound (1)](the-cost-of-close-pairs-in-the-degree-bound.md#two-exclusions) also excludes a positive proportion of the roots having order $Z$ neighbors within angular distance $1/(dZ^\delta)$ for any fixed $\delta>0$.

## The constraint in the reverse direction

Under bounded $\mathcal A$ we have $t=\tau+o(1)$ by (4), and $s=\sigma+o(1)$ since $\sigma\le\tau$. Therefore (14) and the degree-record case (8) give (1).

To check (2) it suffices to work along a subsequence with $\mathcal A$ bounded and tending to its lower limit. By (1), $b\ge1$ and $\liminf\tau\ge b$. We claim $\liminf\sigma\ge1/\sqrt b$. Indeed take a further subsequence with limits $`\sigma_0,\tau_0`$ for $\sigma,\tau$. If $`\sigma_0\ge1`$ we are done. Otherwise $`\tau_0\ge\sigma_0^{-2}>1`$. As $x+1/\sqrt x$ is increasing on $[1,\infty)$, (1) gives $`b\ge\tau_0+1/\sqrt{\tau_0}-\sigma_0\ge\sigma_0^{-2}`$. Set $v=\max(b/4,1/\sqrt b)$ and $K'=\lfloor d/(vZ)\rfloor$. For fixed $t>0$, use the triangular estimate with $M=\lfloor tK'\rfloor$. Since $M\asymp K$, $E(M)=O(Z)$ and

~~~math
        \sigma\le(v/t)V_\mu(M)+o(1),\qquad
        \tau\le(4v/t)V_\mu(M)+o(1).
~~~

Therefore $`\liminf V_\mu(M)\ge t`$. This is precisely [condition (6) for the Abel lower bound](a-tauberian-bound-and-rigidity-at-the-first-angular-scale.md#recovering-local-mass-from-a-long-sum), now at $K'$. We get $\liminf(K'/d)F(e^{-u/K'})\ge-\ln(1-e^{-u})$ for each $u>0$. Take $u>(\gamma/v)\ln2$ and then decrease it to that value, using $K'/K\to\gamma/v$ and monotonicity. This gives (2). As $f$ is strictly increasing, boundedness from (1) and the unique minimizer of $\max(b/4,1/\sqrt b)$ give (3).

These formulas constrain sequences on which ordinary exponential growth could fail. They still allow $H\to0$ and do not give the required absolute positive rate.
