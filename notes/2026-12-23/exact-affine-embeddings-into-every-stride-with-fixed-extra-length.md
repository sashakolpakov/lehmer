# Exact affine embeddings into every stride with fixed extra length

## A question with only two sets

At an $n$-bit prime $p$ take $x$ of order at least $n$. Define

~~~math
 A_v(x)=\sum_{i=0}^{v-1}\{0,x^i\},\qquad
 B_{n,q}(x)=\sum_{0\le qj\lt n}\{0,x^{qj}\}.
~~~

Here and throughout, set sums use independent choices.

**Question.** Is there one fixed integer $q\ge2$ such that, for arbitrarily large $n$, every such input satisfies

~~~math
 \boxed{\displaystyle
      b+w A_{n-\lceil\sqrt n\rceil}(x)\not\subseteq B_{n,q}(x)
                  \quad\text{for all } b,w\in\mathbb F_p,\quad w\ne0\ ?} \tag{1}
~~~

This is equivalent to uniform exponential growth of $`|A_n(x)|`$. The allowance $\lceil\sqrt n\rceil$ can be replaced by **any** integer function tending to infinity and $o(n)$. Neither implication uses a lower bound on the doubling of $`A_n(x)`$.

If the growth bound holds with exponent $c>0$, then $`|A_{n-L}|\ge e^{cn}2^{-L}`$, while $`|B_{n,q}|\le 2^{\lceil n/q\rceil}`$. Choose $q>(\ln 2)/c$. Conversely, if growth fails, for **each** fixed $q$ a fixed extra length $L$ already allows the inclusion at every sufficiently large bit length at some input. We prove a stronger simultaneous version below. The exclusion in (1) is open.

In comparison with [following all prefixes with two endpoint errors](one-sparse-binary-word-for-all-prefixes-in-a-prime-cycle.md#the-question-in-a-cyclic-group), the new requirement is an exact equality at the specified length. The scale and translation must work for the entire input set. The binary output may be chosen afresh at each length.

## Independent targets at several powers

Let $\theta$ be a nontorsion algebraic unit of degree $d$ with no root of unity among quotients of distinct conjugates. Write $H=\ln M(\theta)$. Take positive integers $Q,T,R,L$ and assume

~~~math
             Q H\,T(T+1)/2\le 10^{-6}.
~~~

**Theorem.** There is an absolute $C$ such that the following is sufficient,

~~~math
             L H \ \ge\ d\ln R + C Q^2 T d\ln(2dL).                    \tag{2}
~~~

There are nonzero $`w_1,\ldots,w_T\in\mathbb Z[\theta]`$ working for every $v\ge1$, every $q\le Q$ and every $0\le a\lt q$. Fix $v,q,a$. There are translations $`b_t`$ such that **for every** array of integers $`|u_{t,i}|\le R^t`$ there is one choice of bits satisfying all the equations

~~~math
 \boxed{\displaystyle
  \sum_{\substack{0\le j\lt v+L\\ j\equiv a\bmod q}}\epsilon_j\theta^{tj}
       =b_t+w_t\sum_{i=0}^{v-1}u_{t,i}\theta^{ti}
                            \qquad (1\le t\le T).}                    \tag{3}
~~~

The bits on the left are shared. The $T$ input words on the right are independent. The translations can be taken to be the readings of a single binary word on the allowed sites. In particular even after fixing the first reading at its translation, one can prescribe the other $T-1$ readings throughout their indicated sets. The scales $`w_t`$ can be chosen independently from sets of sizes at least

~~~math
          \exp\big(t(LH-d\ln R)-C Q^2 T d\ln(2dL)\big)-1.             \tag{4}
~~~

We can enlarge $C$ in (2) to leave at least one nonzero choice in (4).

Here is why the main term of (2) is sharp. Even just $q=T=1$ in (3) forces $LH\ge d\ln(2R)$ if the embedding works for arbitrarily large $v$ with the same nonzero integral scale. In each complex embedding integrate the width of the convex hull over projection angles. A segment of complex length $s$ contributes $2s/\pi$ on average, and widths add under Minkowski addition. Thus, with $`\rho=|\sigma\theta|`$,

~~~math
               2R|\sigma w_1|\sum_{i\lt v}\rho^i
                               \le\sum_{i\lt v+L}\rho^i .
~~~

Take the limit of the ratio at the right, multiply over the $d$ embeddings and use $`|N(w_1)|\ge1`$. In fact using all residues of stride $q$ gives

~~~math
                     (L-q+1)H\ge d\ln(2Rq).                            \tag{5}
~~~

Take $v+L$ divisible by $q$. For each embedding use the least output width among the residues. This replaces $`\sum_{i\lt v+L}\rho^i`$ by

~~~math
            \frac{\sum_{i\lt v+L}\rho^i}
                 {\sum_{a=0}^{q-1}\exp(a|\ln\rho|)} .
~~~

Indeed take the first residue for $\rho\ge1$ and the last otherwise. The denominator is at least $`q\exp((q-1)|\ln\rho|/2)`$ by the arithmetic-geometric mean inequality. Now take limits and use $`\sum_\sigma |\ln|\sigma\theta||=2H`$.

The conjugate assumption in the proof can be weakened to $[\mathbb Q(\theta^{qt}):\mathbb Q]=d$ for $q\le Q$, $t\le T$. In particular the single-coordinate case with $Q=2$ needs only preservation of degree under squaring.

## A small real representative in one coordinate

Put $D=Td$. For a fixed $q$ use the minimal polynomials $`P_t`$ of $\theta^{qt}$ and put $`F=\prod_{t=1}^T P_t`$. Each has degree $d$ by the conjugate hypothesis, and log measure $qtH$. The polynomials are distinct since their measures differ. Thus $F$ is squarefree of degree $D$ with $`H_F=\ln M(F)\le10^{-6}`$.

For a monic unit polynomial $U$ write $`V_{U,m}`$ for the first $m$ power columns in the power basis modulo $U$. Write $`\Lambda_U(m)`$ for the lattice of integer coefficient vectors of length $m$ divisible by $U$, and

~~~math
 E_U(z)=\ln\det\Lambda_U(z+\deg U)-z\ln M(U).
~~~

We need a multiple $B$ of $F$, of degree $k$, on which to round, and polynomials $`G_t`$ that isolate single coordinates. We record the details to keep the cost of the alphabet in (2) at $d\ln R$.

Take $\lambda=10^{-5}$ and $`M=\lceil C_0 D\ln(2d)/H\rceil`$ with a sufficiently large absolute $`C_0`$. By the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), $1/H\ll\ln^3(2d)$, using finiteness in bounded degree. In particular $`\ln M\ll (1+\ln C_0)\ln(2d)`$. Apply the [consecutive-width minimization (5)–(6)](a-common-grid-in-the-differences-at-the-quadratic-width.md#a-short-multiplier-between-two-relation-lattices) to $F$. Its Vandermonde bound applies to this squarefree product since the nonzero discriminant is an integer. At widths from $M$ to $2M+1$ it gives $`E_F(m-D)\ll D(1+\ln C_0)\ln(2d)`$.

For clarity, minimize $`\ln\det U+\lambda(m-\mathop{\mathrm{rank}}U)`$ over sublattices $U$ of $`\Lambda_F(m)`$, choosing greatest rank. The codimension is at most $`D+E_F(m-D)/(\lambda-H_F)`$, so is below $M/4$. The [equal-codimension argument](../2026-12-21/the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension) at two successive widths gives a monic multiple $B=F A$ with unit endpoints and a width $M\le j\lt 2M$ with $k=\deg B\le M/4$. For $z=j-k$ the estimates are

~~~math
 \begin{aligned}
   E_B(z)+z\ln M(A)+(\lambda-H_F)(k-D)&\le E_F(j-D),
   \\ \det U&\ge e^{-\lambda h}\quad
           (U\subseteq\Lambda_B(j)^\vee,\ \mathop{\mathrm{rank}}U=h),
   \\ \ln\frac{\det\Lambda_B(i+1)}{\det\Lambda_B(i)}
             &\le\lambda\qquad(i\ge j).
 \end{aligned}                                                        \tag{6}
~~~

In particular $`\ln M(A)<H`$ by taking $`C_0`$ large. Thus $`P_t\nmid A`$ for every $t$. Also $k\ll D\ln(2d)$, and $z/k$ can be made larger than the absolute constant in the potential comparison below.

For every $`m\ge C_1 M`$ the [central binary filling statement following (7)](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits) now gives an integral center $`y_m`$ with

~~~math
   (y_m+V_{B,m}[-0.01,0.01]^m)\cap\mathbb Z^k
                           \subseteq V_{B,m}\{0,1\}^m .              \tag{7}
~~~

Indeed its covering argument uses just the last two bounds of (6) and sufficiently small $j/m$.

For $`U=B/P_t`$ we have $`E_U(d)\ll D\ln(2d)`$. To see this, use the [potential comparison in the proof of (7)](a-common-grid-in-the-differences-at-the-quadratic-width.md#a-short-multiplier-between-two-relation-lattices) with the pair $`P_t,B`$ at the common width $z$. Both excesses there are $O(D\ln(2d))$ by Vandermonde for $`P_t`$ and (6) for $B$. The comparison uses the potential of the quotient as the difference of the two potentials. Minkowski on the first $d$ shifts of $U$, of log determinant $`d\ln M(U)+E_U(d)`$, gives a nonzero integral polynomial $`G_t`$ satisfying

~~~math
     U\mid G_t,\quad \deg G_t\lt k,\quad P_t\nmid G_t,\qquad
                   d\ln\|G_t\|_1\ll D\ln(2d).                        \tag{8}
~~~

Here $`P_t\nmid U`$ and $`\deg(G_t/U)\lt d`$ give nonvanishing. Passage from Euclidean norm to coefficient one-norm costs at most $\sqrt k$.

## Synchronizing the scale across strides and residue classes

Let $`h_q=\lfloor L/q\rfloor-1`$ and $`l=h_q-k`$. Condition (2) gives $`h_q\ge C_1 M`$ and $l\ge d$ with room to spare. In our polynomial coordinate $t$ take

~~~math
 \eta_t=\frac1{400 T(L+1)R^t},\qquad \delta_t=\eta_t/\|G_t\|_1 .
~~~

By the [zonotope estimate (9)](a-common-grid-in-the-differences-at-the-quadratic-width.md#constructing-all-steps-and-all-their-combinations), there are at least $`\delta_t^d\exp((l-d)qtH)`$ integral remainders $f$ modulo $`P_t`$ with real representatives in $`[-\delta_t,\delta_t]^l`$. Indeed the volume of the unit-side zonotope is at least the square root of the sum of squared maximal minors, hence at least $\exp((l-d)qtH)$ by the complementary Gram identity and Jensen. Average over translations of the scaled zonotope and subtract one of the resulting lattice points.

Multiply the integral representative $f$ by $`G_t`$ and reduce modulo $B$. This gives an integral remainder whose values at all the $\theta^{qu}$ for $u\ne t$, $1\le u\le T$, are zero. It also has a real representative of length $`h_q`$ with coefficients bounded by $`\eta_t`$, by multiplying the short real representative by $`G_t`$. Congruence holds because $`B\mid G_tP_t`$. The values at $\theta^{qt}$ are distinct by (8). Denote their set by $`W_{q,t}\subset\mathbb Z[\theta]`$. With $`Z_t=t(LH-d\ln R)`$,

~~~math
            \ln|W_{q,t}|\ge Z_t-O(D\ln(2dL)).                         \tag{9}
~~~

In fact $(L-ql+qd)tH=O(k+d+1)$ since $qtH\le10^{-6}$. The other losses follow from (8) and the definition of $`\eta_t`$.

Now fix $t$. Consider all the sets

~~~math
               U_{q,r}=\theta^{-tr} W_{q,t},\qquad
                  q\le Q,\quad -(q-1)\le r\le q-1 .
~~~

There are $Q^2$ of them. Every member is integral because $\theta$ is a unit. The short real representations give, at each embedding of modulus $`\rho=|\sigma\theta|`$,

~~~math
          |\sigma u|\le R^{-t}\max(1,\rho^{tL})
                              \max(\rho,\rho^{-1})^{tQ}
                         \qquad(u\in U_{q,r}).                        \tag{10}
~~~

For any two sets their difference therefore has cardinality at most $`\exp(Z_t+O(d))`$. Indeed double the radii in (10), then rescale them to their geometric mean by factors of product one, counting a complex place twice. Their geometric mean is $`2\exp((Z_t+2tQH)/d)`$. Distinct algebraic integers have sup distance at least one after rescaling by the nonzero norm of their difference. Packing real intervals and complex disks of radius $1/2$ gives the bound, since $`Z_t\ge0`$.

Choose one member from each set, and record their differences from the member of $`U_{1,0}`$. By (9) and the difference bound, some one record comes from at least

~~~math
           \exp\big(Z_t-O(Q^2D\ln(2dL))\big)
~~~

tuples. Subtract one such tuple from all the others with that record. Each resulting tuple is constant, and different tuples give different constants. Discard zero. This proves the count (4). Every such $`w_t`$ has the following property for **all** the indicated $q,r$,

~~~math
  \theta^{tr}w_t\in W_{q,t}-W_{q,t}.                                 \tag{11}
~~~

Consequently it is the value in coordinate $t$ of an integral remainder modulo $B$ annihilating the other coordinates, with a real representative of length $`h_q`$ and coefficient bound $`2\eta_t`$.

## From the short representatives to arbitrarily long words

Fix $v,q,a$. Use the progression $a+qj$ in $[0,v+L)$, of length $`m\ge h_q`$. For each input position $i$ write

~~~math
             i-a=qj_i+r_i,\qquad j_i=\lfloor i/q\rfloor,\qquad
                      |r_i|\le q-1 .
~~~

For every $t,i$ use (11) at $`r_i`$, shift its remainder by $`X^{j_i}`$, multiply by $`u_{t,i}`$ and add all the remainders modulo $B$. The shifted real representatives fit in $m$ positions, since $`a+q(j_i+h_q-1)\lt v+L`$. At any output position at most $`qh_q\le L`$ input indices contribute per coordinate. Its total coefficient is therefore bounded in absolute value by

~~~math
                        2L\sum_{t=1}^T R^t\eta_t<0.01 .
~~~

This estimate has **no factor depending on $v$**. Apply (7) to the resulting integral remainder plus $`y_m`$. Evaluating at $\theta^{qt}$ and multiplying by $\theta^{ta}$ gives (3) with $`b_t=\theta^{ta}y_m(\theta^{qt})`$. In this expression a remainder vector denotes its power basis polynomial. This proves the simultaneous theorem.

## Returning to the finite question

If uniform growth fails there are nontorsion units of arbitrarily small positive log measure by the [finite lift and small-rate construction](a-single-missing-value-for-any-primitive-list-of-weights.md#why-one-deficit-suffices). We can require the conjugate hypothesis by the [torsion quotient argument](../2026-12-18/the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#simultaneous-sharpness). In detail, partition the conjugates by torsion quotient. The classes have equal sizes by transitivity. The products within the classes form a conjugacy class, and two products cannot have torsion quotient since each is a common power of its representative times a root of unity. The sum of the positive log moduli is unchanged.

Fix any $Q,T,R$. Choose such a unit with $QHT(T+1)/2\le10^{-6}$, and then fix $L$ satisfying (2). For every sufficiently large $n$ there is an $n$-bit prime with a reduction $x$ of order at least $n$ by the [fixed-source prime construction](one-sparse-binary-word-for-all-prefixes-in-a-prime-cycle.md#choosing-one-unit-for-all-the-strides) or the [degree-one prime argument](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes). In fact the fixed-source result permits a positive lower proportion of the primes in each such interval and order in $(\sqrt p,(p-1)/2]$. The finitely many prime divisors of the norms of the chosen $`w_t`$ can be discarded. Reducing (3) gives the same simultaneous inclusion with $x$ in place of $\theta$. Take $v=n-L$ and then restrict the inputs to any shorter word by zero padding. With $T=R=1$, $a=0$ and binary inputs this disproves the proposed exclusion for **every** fixed stride under failure of growth.

## The rate of the largest admissible alphabet

For a fixed unit and $Q,T$ as in the theorem, let $`R_L`$ be the maximum positive integer $R$ admitting (3) with integral nonzero scales independent of $v,q,a$. Set it to zero if none exists. For all large $L$, (2) and (5) give

~~~math
 \frac{LH}{d}-O\big(Q^2T\ln(2dL)\big)
       \le \ln R_L
       \le \frac{(L-Q+1)H}{d}-\ln(2Q).                                \tag{12}
~~~

In particular $`L^{-1}\ln R_L\to H/d`$. Equivalently the least extra length for a given $R$ is $`(d/H)\ln R+O_{\theta,Q,T}(\ln\ln R)`$ as $R\to\infty$. This last statement follows by substituting the claimed upper length with a sufficiently large coefficient of $\ln\ln R$ in (2). The estimate (12) is pointwise in $L$, so it also gives the Abel limit

~~~math
        \lim_{z\uparrow1}(1-z)^2
              \sum_{L\ge1}\ln(1+R_L)z^{L-1}=\frac Hd .
~~~

There is also a direct converse using composition. For positive $`R_L,R_M`$,

~~~math
             R_{L+M}\ge \lfloor(2Q)^{1/T} R_LR_M\rfloor .              \tag{13}
~~~

For each $t$ separately, in each of the $Q$ disjoint residue classes of stride $Q$ use $`2R_M^t`$ applications of (3) at extra length $L$. Take half with a plus sign and half with a minus sign. The translations cancel. The sum of the signed output words has coefficients in $`[-R_M^t,R_M^t]`$ because different classes are disjoint. Its reading at $\theta^t$ can be the first scale times any word of radius $`2Q(R_LR_M)^t`$. Indeed at each input digit just split the desired integer among the copies, with the other input coordinates zero. Use the resulting length-$`v+L`$ signed word as input $t$ at the second stage, of extra length $M$. This time the shared binary output gives all the equations and the new scales are the products of the two scales. This proves (13).

In particular $`\ln R_L`$ on the eventually positive tail is superadditive, so its quotient by $L$ converges to its supremum on that tail. To see this, for any fixed admissible block length repeat the block, leaving a remainder between the start of the tail and that start plus the block length. The remainder contributes a nonnegative logarithm. Thus even knowing only the Abel limit identifies the ordinary slope, since any limiting slope gives the same Abel limit by summing the linear term. For $T=1$ the stronger sequence $`\ln(2Q R_L)`$ is superadditive and gives the same slope.

Neither direction supplies a positive lower bound on $H$ as the field varies. The finite question (1) asks for an obstruction even when all that is required is the inclusion of one ordinary binary set.
