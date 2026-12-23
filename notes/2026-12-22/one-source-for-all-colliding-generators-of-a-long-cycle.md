# One source for all colliding generators of a long cycle

A single collision at a generator means that two different binary words give the same trace sum. We bound the number of generators with even one collision by a constant times the word length. A small log support at just **one** generator reduces this bound for **all** generators. We also lift all the collisions to rational powers of a common algebraic unit.

## Finite statement

Let $q$ be a sufficiently large prime, $b\ge2$ an integer coprime to $q$ and $y$ a residue modulo $b$. Suppose $`\Psi_q(y)=0\bmod b`$, with $`\Psi_q`$ the minimal polynomial of $2\cos(2\pi/q)$. Write

~~~math
    C_0=2,\quad C_1=y,\quad C_{i+1}=yC_i-C_{i-1},\qquad
    S_m(a)=\ln\left|\left\{\sum_{i=1}^m e_i C_{ai}\bmod b:
                                           e_i\in\{0,1\}\right\}\right|.
~~~

The trace is even and periodic modulo $q$. Count nonzero $a\bmod q$ up to sign. Put

~~~math
   \mathcal A_m=\{a:S_m(a)\lt m\ln 2\},\qquad
   g=\frac1m\min_a S_m(a),\qquad H_0=\frac{2\ln b}{q}.
~~~

All logs are natural unless the base is specified.

**Theorem.** For an absolute constant $C$, suppose $1\le m\le\sqrt q$ and

~~~math
                       \ln b>C m\sqrt q\ln(2m).                       \tag{1}
~~~

Then

~~~math
       |\mathcal A_m|\ll m,\qquad
       |\mathcal A_m|\ll m \exp\big(-c g^{-1/3}\ln(1/g)\big)
                     \quad\text{for sufficiently small }g,           \tag{2}
~~~

with absolute constants. Outside this set **all** $2^m$ sums are different. In particular if $`m=\lfloor\log_2 q\rfloor`$ and $`H_0\ge g/2`$, the hypotheses hold automatically for large $q$. Indeed $`C_a`$ cannot vanish at any prime dividing $b$, since a corresponding root of unity of order $q$ would have fourth power one. Thus $mg\ge\ln2$.

The theorem applies to an arbitrary quotient satisfying (1). It uses no assumption about agreement of word partitions between divisors, no chosen factorization of $b$ and no prescribed algebraic lift. The linear order in (2) cannot in general be reduced. A family attaining linear order unconditionally is given below.

## The common powers and the rational labels

If $`\mathcal A_m`$ is nonempty, choose any $`a_0\in\mathcal A_m`$. There is a nontorsion algebraic unit $\alpha$ and, for every $`a\in\mathcal A_m`$, a nontorsion unit $`\beta_a`$ with $`\beta_{a_0}=\alpha`$. Choose signs of the steps so there are coprime positive integers $`r_a,k_a`$ satisfying

~~~math
          a/a_0=r_a/k_a\bmod q,\qquad \beta_a^{k_a}=\alpha^{r_a}.
                                                                        \tag{3}
~~~

Every pair of binary words agreeing at $a$ agrees over the algebraic numbers with weights $`\beta_a^i+\beta_a^{-i}`$. Extra equalities over the algebraic numbers are allowed.

There is one residue $`a_*\ne0\bmod q`$, one integer $D\ge1$ and one height $h>0$ such that every step on the list has a reduced positive label $`u_a/v_a`$ with

~~~math
       \boxed{\begin{aligned}
         a &= a_* u_a/v_a\bmod q,\qquad
         &&v_a\le 2m/D,
         \\ u_a D h&\le\tfrac12\ln(1+2m/v_a),\qquad
         &&Dh\ge\frac1{C_0\Phi(D)},
         \\ \Phi(D)&=\left(\frac{\ln(2D)}{\ln\ln(5D)}\right)^4,\qquad
         &&C_0=1.4\cdot10^{42}.
       \end{aligned}}                                                  \tag{4}
~~~

For fixed $`a_*`$ the labels in (4) are unique. When $m\ln(2m)=o(\sqrt q)$, the reduced positive ratio between any two labels is determined by the two finite steps up to sign, within the bounds proved below.

A stronger size assumption

~~~math
                    \ln b>C\big(m\sqrt q\ln(2m)+m^3\ln^2(2m)\big)     \tag{5}
~~~

gives **compatible powers** in (3). There is a single algebraic unit $\delta$ with $\delta^L=\alpha$, $`L=\mathop{\mathrm{lcm}}_a k_a`$, such that one can take $`\beta_a=\delta^{Lr_a/k_a}`$ for every step. This applies in particular in the stated log-length test.

## Preparing all the relations of a generator

For every prime power $p^e\Vert b$ choose a $`q`$th root of unity $`z_p`$ in the algebraic closure of the $p$-adic field with

~~~math
               z_p+z_p^{-1}=y\bmod p^e,\qquad \mathrm{ord}(z_p)=q .
~~~

Indeed the two roots of $X^2-yX+1$ modulo $p$ are primitive $`q`$th roots by $`\Phi_q(X)=X^{(q-1)/2}\Psi_q(X+X^{-1})`$. They are distinct and Frobenius permutes them, so $p\equiv\pm1\bmod q$. In the unramified extension of degree at most two, lift one root of the quadratic by Hensel's lemma, using an integer representative of $y$. Its $`q`$th power is one modulo $p^e$ by the same identity. A second application of Hensel's lemma to $X^q-1$ gives $`z_p`$. Use valuations $`v_p(p)=1`$.

For a pair of different words agreeing at $a$, subtract the words to get coefficients $`c_i`$ and let $l$ be the largest index with $`c_l\ne0`$. After a sign choice the polynomial

~~~math
                      X^l\sum_{i=1}^l c_i(X^i+X^{-i})
~~~

is monic with constant coefficient one. Its degree is at most $N=2m$ and its coefficients are in $`\{-1,0,1\}`$. It vanishes at $`z_p^a`$ modulo $p^e$ for every such $p$. Both choices of sign of $a$ give the same collection $`\mathcal F_a`$ of polynomials.

For $`a\in\mathcal A_m`$ let $`Q_a`$ be the monic gcd over $\mathbb Q$ of this entire collection. It has integer coefficients and is allowed initially to be one. Write $H(P)=\ln M(P)$ for log Mahler measure. Jensen and Parseval give

~~~math
                  \deg Q_a\le N,\qquad H(Q_a)\le\tfrac12\ln N .
~~~

Here the polynomials in $`\mathcal F_a`$ have at most $N$ nonzero coefficients. We need a simultaneous bound on the cost of taking their gcd. There is an integer $`B_a\ge1`$ such that

~~~math
           \ln B_a\le N\ln N,\qquad
           B_a Q_a(z_p^a)=0\bmod p^e\quad(p^e\Vert b).               \tag{6}
~~~

To prove this, use the coefficient vectors through degree $2N-1$ of $X^jF$ for $`F\in\mathcal F_a`$ and $`0\le j<N`$. Their rational span contains $`Q_a`$. In fact choose one $`F_*`$ of largest degree. In the quotient by $`F_*`$ the ideal generated by the other polynomials contains $`Q_a`$ modulo $`F_*`$, and the multipliers may be taken of degree below $`\deg F_*`$. Subtract these products from $`Q_a`$. The remaining multiple of $`F_*`$ has multiplier of degree below $N$, including the case of a single polynomial. Use a basis of the span from the original vectors and a nonsingular square minor on those rows. Its absolute determinant $`B_a`$ is at most $(\sqrt N)^{2N}$ by Hadamard. Cramer's rule expresses $`B_a Q_a`$ as an integral combination of the rows, proving (6).

## Choosing one irreducible factor for all generators

Fix one $`F_0\in\mathcal F_{a_0}`$. Factor it into monic irreducible factors $`P_i`$ over $\mathbb Z$, keeping repeated copies. Put $`d_i=\deg P_i`$ and $`H_i=H(P_i)`$. Thus

~~~math
                  \sum_i d_i\le N,\qquad \sum_i H_i\le\tfrac12\ln N.
~~~

For each $p^e\Vert b$, view these polynomials in the algebraic closure of the local field. Distribute total weight $e$ among the roots $\lambda$ of the factors, with copies, so that each weight is nonnegative and at most $`v_p(\lambda-z_p^{a_0})`$. This is possible since $`v_p(F_0(z_p^{a_0}))\ge e`$. Denote the sum of the weights assigned to factor $`P_i`$ at $p$ by $`w_{i,p}`$ and put

~~~math
                  W_i=\sum_{p\mid b}w_{i,p}\ln p,\qquad
                  \sum_i W_i=\ln b .
~~~

A factor of positive weight cannot be cyclotomic. A root of unity reducing to order $q$ has order divisible by $q$ and hence degree at least $q-1>N$.

Fix $i,a$ and a representation $`a/a_0=r/k\bmod q`$ after a sign choice, with $1\le r,k\le T$ and $k$ prime to $q$. We call a positively weighted root $\lambda$ at $p$ compatible for this representation if some root $\mu$ of $`Q_a`$ satisfies

~~~math
                \mu^k=\lambda^r,\qquad v_p(\mu-z_p^a)>0 .
~~~

**Weight estimate.** The total incompatible weight of $`P_i`$, summed with the factors $\ln p$, is at most

~~~math
        A_i(T)=N\ln N+N d_i\ln2+
                           T\big(N H_i+\tfrac12 d_i\ln N\big).         \tag{7}
~~~

For the proof form the integer

~~~math
       R=\prod_{\substack{P_i(\lambda)=Q_a(\mu)=0
                            \\ \lambda^r\ne\mu^k}}(\lambda^r-\mu^k).
~~~

Keep multiplicities and use the empty product one. The product is nonzero, integral and Galois invariant. The same multiset of differences can be used over each local field. Bounding each factor by $`2\max(1,|\lambda|)^r\max(1,|\mu|)^k`$ gives $`\ln |R|\le A_i(T)-N\ln N`$.

At $p$ write $`x_\lambda`$ for an incompatible weight and $`y_\mu=v_p(\mu-z_p^a)`$. When $`x_\lambda,y_\mu>0`$, the difference $\lambda^r-\mu^k$ is nonzero by incompatibility. Its valuation is at least $`\min(x_\lambda,y_\mu)`$ since $`z_p^{a_0r}=z_p^{ak}`$. All other differences retained in $R$ have nonnegative valuation. Thus

~~~math
        v_p(R)\ge\sum_{\lambda,\mu}\min(x_\lambda,y_\mu)
           \ge\min\left(\sum_\lambda x_\lambda,\sum_\mu y_\mu\right),
~~~

where the first index runs over incompatible roots. The last inequality follows by summing first over one index and then over the other. As $`\sum_\lambda x_\lambda\le e`$ and $`\sum_\mu y_\mu\ge e-v_p(B_a)`$ by (6), the total incompatible weight is at most $`v_p(R)+v_p(B_a)`$ at $p$. Multiplying by $\ln p$ and summing gives (7).

### The first application

Dirichlet approximation gives a reduced representation of each $`a/a_0`$ up to sign with $`r,k\le T_0=\lceil\sqrt q\rceil`$. For example take the smallest circular gap among the first $`T_0+1`$ multiples starting with zero and cancel the gcd of the numerator and denominator. Use $r=k=1$ at $`a_0`$. We have

~~~math
              \sum_i A_i(T)\ll m^2\ln(2m)+T m\ln(2m).                \tag{8}
~~~

Under (1) we can choose a factor $`P_i`$ with $`W_i>A_i(T_0)`$. For this one factor and **each** generator there is a compatible root at some prime. Thus for a fixed complex root $\alpha$ of $`P_i`$ there is a root $`\beta_a`$ of $`Q_a`$ with $`\beta_a^k=\alpha^r`$. Indeed the polynomial equations hold over the algebraic numbers and conjugation can take the chosen root of $`P_i`$ to $\alpha$. This includes $`Q_{a_0}(\alpha)=0`$. These units are nontorsion since $`P_i`$ has positive weight. Each $`Q_a`$ divides every polynomial in $`\mathcal F_a`$, proving the asserted implication for all collisions.

## Extracting the primitive height

Write $\mathcal B=\mathbb Q^{\rm ab}$. Choose an integer $s\ge1$ divisible by the orders of all root-of-unity quotients among the conjugates of $\alpha$. The distinct conjugates of $\alpha^s$ remain distinct under every positive power. Thus every positive power of $\alpha^s$ generates the same field over the rationals. Put

~~~math
           E=\mathcal B(\alpha^s),\qquad D=[E:\mathcal B].
~~~

For algebraic numbers $\xi$ such that $\xi^j=\alpha^l$ for some integers $j>0$, $l$, put $t(\xi)=l/j$. This rational number is well defined by nontorsion, additive under multiplication, and zero exactly on roots of unity. Every such $\xi$ is a unit and its absolute logarithmic Weil height is $`|t(\xi)|h_{\rm W}(\alpha)`$.

Restrict first to these $\xi$ in $E$. For $t(\xi)\ne0$, $\mathcal B(\xi)=E$ because $\xi^{js}=\alpha^{ls}$. Thus by [Rovera, Theorem 1.2](https://arxiv.org/pdf/2612.08848#page=2), their nonzero heights are bounded below by $`1/(C_0 D\Phi(D))`$. The image under $t$ is an additive subgroup of $\mathbb Q$ containing $s$ and separated from zero away from its origin. It is generated by a least positive element $t(\gamma)$, attained at a unit $\gamma\in E$. Put $`h=h_{\rm W}(\gamma)`$.

For each $`\beta=\beta_a`$ in (3) write $t(\beta)/t(\gamma)=u/v$ in lowest positive terms. Then $\beta^v=\zeta\gamma^u$ for some root of unity $\zeta$, so $\eta=\beta^v$ lies in $E$. Also

~~~math
   [E(\beta):E]=v,\qquad
   [\mathbb Q(\beta):\mathbb Q(\eta)]=v,\qquad
   H(\beta)=H(\eta)=u h\deg\eta,\qquad \deg\eta\ge D .                \tag{9}
~~~

Here $H$ of an algebraic unit means log Mahler measure of its minimal polynomial. To prove the first equality let $j=[E(\beta):E]\le v$. Each conjugate over $E$ is $\beta$ times a root of unity, so the relative norm belongs to $E$ and has $t$-value $j t(\beta)$. The definition of $\gamma$ forces $v\mid j$. The second equality follows since $\mathbb Q(\eta)\subseteq E$ and $\beta^v=\eta$. The height formulas give the third equality and $\mathcal B(\eta)=E$ proves the last bound.

A nonzero polynomial from $`\mathcal F_a`$ vanishes at $\beta$. Group its terms by exponents modulo $v$. The first $v$ powers of $\beta$ are independent over $E$, so each class vanishes separately. Some class gives a nonzero integer polynomial vanishing at $\eta$, of degree at most $N/v$, with coefficients in $`\{-1,0,1\}`$. Therefore $\deg\eta\le N/v$ and Jensen gives

~~~math
                         uDh\le H(\eta)\le\tfrac12\ln(1+N/v).
~~~

This proves the inequalities in (4).

### Uniqueness of the rational comparisons

For any two labels from (4) their cross products are bounded by

~~~math
         u_a v_{a'}\le\frac{m\ln(1+2m)}{D^2 h}
                      \ll m\ln(2m),                                  \tag{10}
~~~

since $\Phi(D)/D$ is bounded. This suffices to make denominators invertible and labels distinct for a fixed $`a_*`$ and fixed $D,h$. Even when comparing two choices of $D,h$, the individual bounds $u\ll\ln^5(2m)$ and $v\le2m$ from (4) and $D\le2m$ make the cross products $o(q)$ since $m\le\sqrt q$. To see the claim for the ratios themselves observe that

~~~math
           \frac{r_a}{k_a}
              =\frac{t(\beta_a)}{t(\alpha)}
              =\frac{u_a v_{a_0}}{v_a u_{a_0}} .
~~~

Thus $`a_*=a_0v_{a_0}/u_{a_0}`$ gives (4). For any two steps the ratio between their labels has numerator and denominator $O(m\ln(2m))$ by (10). If $m\ln(2m)=o(\sqrt q)$, two such reduced fractions agreeing up to sign modulo $q$ agree over the rationals, since the sum of their cross products is below $q$. This recovers the ratio independently of the original choice of $`a_0`$ or the algebraic lifts.

## Counting and the effect of one small support

Summing over the denominators in (4) gives

~~~math
      \boxed{\displaystyle
       |\mathcal A_m|
         \le\frac{m(1+\ln(1+D))}{D^2 h}
         \le C_0m\,\frac{(1+\ln(1+D))\Phi(D)}D .}                     \tag{11}
~~~

Indeed the decreasing function $\ln(1+N/x)$ on $`0<x\le N/D`$ is at most $\ln(1+D)+\ln((N/D)/x)$. Integrate from zero to $N/D$ to bound its sum at the positive integers. This proves the linear bound.

For small $g$ choose $`a_0`$ minimizing $`S_m`$. The native trace count at $\alpha$ is at most $e^{mg}$ by the lifting conclusion. The ordinary log support $S$ on $\alpha,\ldots,\alpha^m$ satisfies

~~~math
 S\le 2mg+\ln2\le3mg,\qquad
 (\alpha-\alpha^{-1})\alpha^i
    =\alpha(\alpha^i+\alpha^{-i})-(\alpha^{i-1}+\alpha^{1-i}).
~~~

The two trace readings determine the ordinary one and the second uses at most one extra bit. By the [small ordinary count converse and endpoint gain (5)](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain), $H(\alpha)\le S/m\le3g$ when $g$ is small enough. For $`\eta=\alpha^{v_{a_0}}`$, (9) therefore gives

~~~math
          H(\eta)\le3g,\qquad D\le\deg\eta\le 3C_0gD\Phi(D).
~~~

In particular $D\to\infty$ as $g\to0$. Since $\ln\deg\eta\sim\ln D$ in this limit, the [one-variable lower bound (1)](a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md) gives

~~~math
             g\gg\left(\frac{\ln\ln D}{\ln D}\right)^3,\qquad
             \ln D\gg g^{-1/3}\ln(1/g).
~~~

The second inequality follows by using $\ln D\gg g^{-1/3}$ first and substituting back. This proves the small-rate estimate in (2) by (11).

We can also restrict to small supports on the left. For every sufficiently small $w>0$ and the same $D,h$ we have

~~~math
      \#\{a:S_m(a)\le wm\}
          \ll\frac{m w^2}{D^2 h\ln(1/w)}.                             \tag{12}
~~~

Indeed for each such $a$ the previous argument gives $`H(\beta_a)\le3w`$, so $`u_a\le3w/(Dh)`$. Apply the [rank estimate (3) for a progression](a-rank-term-above-the-measure-on-every-slow-mask.md#statement-at-one-prime) at the unit $`\beta_a`$ and the ordinary mask of length $m$ and rate at most $3w$. Dropping the measure term gives $`\lceil m/\deg\beta_a\rceil\gg\ln(1/w)/w`$, so $`v_aD\le\deg\beta_a\ll mw/\ln(1/w)`$. Counting pairs proves (12).

## Every shorter prefix with the same parameters

For $1\le t\le m$ define $`\mathcal A_t`$ as before at length $t$, and put

~~~math
             g_*=\min_{1\le t\le m}\frac1t\min_a S_t(a).
~~~

Under (1), one choice of the lifts and rational labels works at every such length. In fact for $`a\in\mathcal A_t`$ every collision at length $t$ pads by zeros to one at length $m$. The proof of (4) by splitting any one relation therefore gives

~~~math
               v_a\le 2t/D,\qquad u_aDh\le\tfrac12\ln(1+2t/v_a).
~~~

Consequently (11) holds with $t$ on the right for $`|\mathcal A_t|`$. When $`g_*`$ is small, apply the ordinary support estimate at a minimizing pair of length and step, with its assigned unit $`\beta_a`$ from the common list. Equation (9) at that step gives the same lower bound on $\ln D$ in terms of $`g_*`$ as above. Thus

~~~math
     \boxed{\displaystyle
      |\mathcal A_t|\ll t \exp\big(-c g_*^{-1/3}\ln(1/g_*)\big)
                              \qquad(1\le t\le m).}                   \tag{13}
~~~

A low rate at a single length gives the bound simultaneously below and above that length within this range. For example let $`n=\lfloor\log_2 q\rfloor`$ and suppose $`H_0\ge \min_a S_n(a)/(2n)`$. Then $\ln b\gg q/\ln q$ since $`\min_a S_n(a)\ge\ln2`$. Thus (1) holds for $m=\lfloor\sqrt q/(\ln q)^3\rfloor$, and a sufficiently small rate at $n$ yields (13) through this larger cutoff with that rate in place of $`g_*`$.

For the first collision time $`J_a=\min\{t\le m:a\in\mathcal A_t\}`$, omitting steps with no collision, summation of the counting bound yields

~~~math
    \frac{1-z}{z}\sum_{a\in\mathcal A_m} z^{J_a}
          \ll \exp\big(-c g_*^{-1/3}\ln(1/g_*)\big)
                                  \qquad(0\lt z<1).
~~~

Indeed the sum before normalization is $`(1-z)\sum_{t\ge1}|\mathcal A_{\min(t,m)}|z^t`$, to which (13) applies.

## One choice of roots for all the fractions

Under (5) we can choose the factor at the first application of (7) with

~~~math
                 W_i>A_i(T_0)+C_1m A_i(C_2m\ln(2m)),
~~~

where $`C_1,C_2`$ are absolute upper-bound constants in $`|\mathcal A_m|\le C_1m`$ and (10) with right side $`C_2m\ln(2m)`$. This follows from (8) after increasing $C$ in (5). The first application gives (3) and hence (10), and (11) bounds the number of steps. In particular the same reduced representations $`r_a/k_a`$ used above have $`r_a,k_a\le C_2m\ln(2m)`$. Apply (7) again at this bound and sum over $`a\in\mathcal A_m`$. The total incompatible weight is strictly below $`W_i`$. There is one prime $p$ and one positively weighted root $\lambda$ at that prime compatible for **all** steps.

Recall $`L=\mathop{\mathrm{lcm}}_a k_a`$. Every $`k_a\le T_0<q-1\le p`$ for large $q$, so $p\nmid L$. Choose an $`L`$th root $\delta$ of $\lambda$ reducing to $`z_p^{a_0/L}`$, interpreting division in the exponent modulo $q$. This is possible by Hensel's lemma since $\lambda$ reduces to $`z_p^{a_0}`$. For every step, $`\delta^{Lr_a/k_a}`$ is a $`k_a`$th root of $`\lambda^{r_a}`$ reducing to $`z_p^a`$. There is only one such root, since the $`k_a`$th roots of unity have distinct reductions. Compatibility shows that this root annihilates $`Q_a`$. Transport the algebraic numbers to the complex numbers with $\lambda$ mapping to $\alpha$. This proves the compatible-powers assertion under (5).

## A family with linearly many collisions

Take $P(X)=X^4-X^3-X^2-X+1=X^2Q(X+X^{-1})$ with $Q(T)=T^2-T-3$. It is irreducible since its reduction modulo two is the fifth cyclotomic polynomial, irreducible there because two has order four modulo five. It has a real root above one since $`P(1)<0`$. At each sufficiently large prime $q$ take $`b=\gcd(Q(y),\Psi_q(y))`$ maximized over $y$. By the [fixed-polynomial cyclic quotient theorem](../../research/lehmer-mahler-measure/one-modular-trace-captures-the-reflected-coloring-rate.md), $b$ is coprime to $q$ and $2\ln b\sim qH(P)$. Thus (5) holds for $`m=\lfloor\log_2 q\rfloor`$. The relation $P(Z)=0$ in the quadratic algebra with $Z^2-yZ+1=0$ gives

~~~math
                         C_5-C_4-C_3-C_2+C_1=0\bmod b
~~~

by multiplying by $Z$ and adding the inverse reading. Hence every step $a=1/k\bmod q$ with $1\le k\le m/5$ has a collision, at times $k,2k,\dots,5k$.

This example establishes the linear order for collisions alone. The bound in (2) on their number at small $g$ does not exclude a positive but very small fraction of $m$ at each fixed positive $g$. The uniform lower bound on $g$ remains open.
