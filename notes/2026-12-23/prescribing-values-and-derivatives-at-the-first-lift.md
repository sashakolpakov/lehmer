# Prescribing values and derivatives at the first lift

A single zero-one polynomial can separate from the empty word at **every** lift of a given prime residue. For a root of a small-measure polynomial, we locate this transition to within an additive error in the log count depending only on the degree. The error is independent of the prime. The leading length still depends on the log Mahler measure.

## A single word that separates at every lift

Let $\alpha$ be a nontorsion algebraic unit with minimal polynomial $P$, degree $d$ and $`0<H=\ln M(P)\le5\cdot10^{-7}`$. Let $\nu$ count its conjugates of modulus one, counting both members of each complex pair. Set

~~~math
       O=\mathbb Z[\alpha],\qquad L=d\ln(2d),\qquad
       V_m=e^{mH}m^\nu,\qquad
       \mathcal B_m=\left\{\sum_{i=0}^{m-1}\epsilon_i T^i:
                                  \epsilon_i\in\{0,1\}\right\}.
~~~

Let $p$ be a prime and $x$ a root of $P$ modulo $p$, with $\ln p\ge C L$ for a sufficiently large absolute $C$. The root is simple by the discriminant bound below. Let $`y_a\bmod p^a`$ be the unique root of $P$ lifting $x$, starting with $`y_1=x`$.

**Theorem.** With absolute constants $`C_1,C_2`$ and $C$ sufficiently large, the following hold at every $m\ge1$.

* If $`\ln V_m\le\ln p-C_1 L`$, every pair of words in $`\mathcal B_m`$ agreeing at $x$ modulo $p$ agrees at $`y_a`$ modulo $p^a$ for **every** $a\ge1$.
* If $`\ln V_m\ge\ln p+C_2 L`$, there are at least
  $`e^{-C_1 L}\min\{p,V_m/p\}`$ **different nonzero** $c\bmod p$ for which some $`F\in\mathcal B_m`$ satisfies

~~~math
            \boxed{F(z)\equiv cp\pmod{p^2}
                       \quad\text{for every }z\equiv x\bmod p.}       \tag{1}
~~~

* If $`\ln V_m\ge2\ln p+C_2 L`$, one can prescribe $c$ arbitrarily, including $c=1$.

Let $u>0$ solve $uH+\nu\ln u=\ln p$. The first width admitting (1) with $c\ne0$, and the first width at which any collision modulo $p$ separates at the particular lift $`y_2`$, both lie in

~~~math
                        u+O(L/H).                                    \tag{2}
~~~

Indeed the derivative of the left side defining $u$ is at least $H$. At fixed $\alpha$ this gives $`(\ln p-\nu\ln\ln p)/H+O_\alpha(1)`$ for both lengths. For the fixed-source asymptotic we let the prime tend to infinity through those admitting a root.

In the [one-new-value test (3)](one-binary-polynomial-constant-on-the-lifts-of-a-residue.md#one-new-value-suffices), the word in (1) with $c\ne0$ and the empty word agree at $x$ and differ at all $p$ lifts simultaneously. The result uses no order condition on $x$. For the multipliers in that test it gives a sharp threshold when a source as above is available. The first line shows why a bound independent of $H$ is still needed for the uniform test.

## Prescribing Taylor coefficients at the same length

For a polynomial $F$, let $F^{[i]}(z)$ denote the coefficient of $U^i$ in $F(z+U)$. Thus $F^{[0]}=F$ and $F^{[1]}=F'$. We prove the following general statement for positive integers $a,j$. Here allow any $H>0$ with $jH\le10^{-6}$. Put $E=j^2 L$. Suppose

~~~math
             \ln p\ge C E,\qquad \ln V_m\ge a\ln p+C_2 E .
~~~

For any prescribed $`t_0,\ldots,t_{j-1}\bmod p^a`$ there are at least

~~~math
        \boxed{V_m e^{-C_1 E}/p^a}                                   \tag{3}
~~~

**distinct values** $F(\alpha)$ with $`F\in\mathcal B_m`$ satisfying

~~~math
                  F^{[i]}(y_a)=t_i\bmod p^a
                                 \qquad (0\le i\lt j).                \tag{4}
~~~

One may require any integer number of ones within $0.001m$ of $m/2$. The constants are absolute and may increase between statements. In particular the coefficient of $\ln p$ in the sufficient log size is $a$, independently of the number of derivatives. This coefficient is necessary for covering all the values $`t_0`$ by the upper bound $`|\{F(\alpha):F\in\mathcal B_m\}|\le V_m e^{O(L)}`$.

### Deducing the first-lift assertion

For $s\ge1$ put $`I_s=\ker(O\to\mathbb Z/p^s)`$ using $`\alpha\mapsto y_s`$. This is an ideal of index $p^s$. The [embedding estimate and packing bound (1)](from-injectivity-to-full-coverage-with-prescribed-binary-digits.md#uniform-bounds-at-the-embeddings) give two facts.

* The absolute norm of any nonzero difference of readings at $\alpha$ is at most $`V_m e^{O(L)}`$. A nonzero element of $`I_s`$ has absolute norm at least $p^s$.
* Each class modulo $`I_s`$ contains at most $`e^{O(L)}\max\{1,V_m/p^s\}`$ different readings at $\alpha$.

The first fact with $s=1$ proves the first part of the theorem, since equality in $O$ implies equality at every $`y_a`$. Apply (3) with $j=2$, $a=1$, $`t_0=t_1=0`$. Divide its lower bound by the second fact with $s=2$. This gives at least $`e^{-O(L)}\min\{p,V_m/p\}`$ different values $`F(y_2)`$ modulo $p^2$, all multiples of $p$. Each remains constant at every lift by the vanishing derivative. Increasing $`C,C_2`$ makes the bound at least two, so removing zero costs at most a factor two. Finally $j=a=2$, $`t_0=cp`$, $`t_1=0`$ prescribes any desired multiple. This proves (1)–(2) from (3).

## A lattice for rounding modulo a power of the minimal polynomial

Here are the ingredients for (3). For a monic integral $B$ with unit constant term write $`H_B=\ln M(B)`$, and let $`T_B(w)`$ be the lattice of integral multiples of $B$ in $w$ coefficient positions. Use covolumes in real spans. For $v\ge0$ write

~~~math
                E_B(v)=\ln\det T_B(v+\deg B)-vH_B .
~~~

This is nonnegative and nondecreasing by Jensen and Parseval on successive orthogonalized shifts. We construct $Q=P^j A$ monic integral, with unit constant term and $k=\deg Q$, and an integral multiplier $G$ with

~~~math
 \begin{gathered}
   k\ll E,\quad T-1\mid A,\quad A\mid G,\quad P\nmid G,\quad
   \deg G\lt k,\qquad \ln\|G\|_1\ll j^2\ln(2d).
 \end{gathered}                                                       \tag{5}
~~~

Here $`\|\cdot\|_1`$ is coefficient one-norm. We also obtain a center $Y\in\mathbb Z[T]$ of degree below $k$ with the following property. Write $V$ for the remainder map on $m$ positions modulo $Q$ in the power basis. For $`m\ge C_3 E/H`$ and a prescribed total $t$ as in (3), $Y(1)=t$ and every **integral** remainder in

~~~math
                  Y+V[-0.01,0.01]^m
                  \quad\text{of value }t\text{ at }1                 \tag{6}
~~~

is represented by a binary word of width $m$.

### The repeated-root estimate

Set $B(T)=P(T)^j\cdot(T-1)$, $\lambda=2jH$, $`M=\lceil C_0 E/H\rceil`$ for a sufficiently large absolute $`C_0`$. The [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $j\le 1/H\ll(\ln(2d))^3$. For $M\le w\le 2M+1$ we have

~~~math
     E_B(w-\deg B),\ E_{P^j}(w-jd)\ll(1+\ln C_0)E .                  \tag{7}
~~~

Indeed the covolume for either polynomial is the [row volume of its remainder matrix](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width). Change coordinates to Taylor coefficients at the roots through the given multiplicities. The absolute determinant of the change is at least one. By the confluent Vandermonde identity with Taylor normalization it is the absolute product of pairwise differences of distinct roots, each raised to the product of the two multiplicities. Its square up to sign is a nonzero integer by the discriminant of $P$ and, when included, $P(1)\ne0$. At each root $\beta$ the Taylor row of order $i$ has norm at most $`w^{i+1/2}\max(1,|\beta|)^w`$. Hadamard's bound gives log volume at most $wjH+(j^2d+1)\ln(w)/2$. This proves (7). The same simple Vandermonde bound gives $`|\mathop{\mathrm{disc}} P|\le d^d e^{2(d-1)H}`$, which justifies simplicity at the stated primes.

### Choosing the polynomial and its multiplier

Use the [consecutive width minimization (5)–(6)](a-common-grid-in-the-differences-at-the-quadratic-width.md#a-short-multiplier-between-two-relation-lattices) on sublattices of $`T_B(w)`$, minimizing log covolume plus $\lambda$ times codimension in width $w$, with greatest rank at ties. Its argument uses divisibility and unit endpoints, allowing repeated factors. At a minimizing codimension $`k_w`$ we have

~~~math
             jH(k_w-\deg B)\le E_B(w-\deg B).
~~~

In particular $`k_w/M`$ is arbitrarily small for large $`C_0`$. The codimensions do not increase. At consecutive equal codimensions $k$ at widths $w,w+1$ the minimizers are the full fitting multiples of a monic integral $Q$ divisible by $B$ with unit constant term. Write $v=w-k$. The comparison with the full trial gives

~~~math
        E_Q(v)+vH_A+jH(k-\deg B)\le E_B(w-\deg B).
~~~

Here $A=Q/P^j$ includes $T-1$. Thus $`H_A<H`$ by $v\ge M/2$ and the choice of $`C_0`$, so $P\nmid A$. Also $k\ll E$. Indeed the first $k$ shifts of $Q$ contain two triangular blocks with absolute determinants one, so their Gram determinant is at least $2^k$ by log concavity of determinant. Hence $`E_Q(v)\ge E_Q(k)\ge k((\ln 2)/2-H_Q)\gg k`$, since $`H_Q\le2jH`$.

The [short multiplier proof (7)](a-common-grid-in-the-differences-at-the-quadratic-width.md#a-short-multiplier-between-two-relation-lattices) now gives $`E_A(d)\ll E`$. More explicitly, at common width $v$ the [potential comparison (2)–(3)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) applies since $v/k$ can be made sufficiently large. In its notation $`L_Q,L_{P^j}\ll E`$ by (7), monotonicity and the degree bounds. Testing $`f_A=f_Q-f_{P^j}`$ against the maximizing density of $A$ gives

~~~math
       E_A(d)\le L_A\le
       2\sqrt{L_A}(\sqrt{L_Q}+\sqrt{L_{P^j}})+3(L_Q+L_{P^j}).
~~~

This proves the claim. The first $d$ shifts of $A$ therefore span a rank-$`d`$ lattice of log covolume $O(E)$. Minkowski gives a nonzero polynomial $G$ of Euclidean norm at most $2\sqrt d\exp(O(E/d))$. Its multiplier of $A$ has degree below $d$, so $P\nmid G$. Bounding its one-norm by $\sqrt{k}$ times its Euclidean norm proves (5).

### The binary center

At the equal codimensions, comparison with a padded lower minimizer gives log determinant increment at most $\lambda$ for the shift lattices of $Q$. Testing kernels of primitive dual sublattices gives covolume at least $e^{-\lambda s}$ for every rank-$`s`$ sublattice of $`T_Q(w)^\vee`$. Thus the [covering argument](a-binary-grid-with-arbitrary-local-bit-prescriptions.md#the-covering-estimate-after-deletion) applies with no sites deleted, using $jH$ in place of $H$. The hypotheses are exactly the two stability bounds just obtained, $jH\le10^{-6}$ and $(2w+1)/m$ sufficiently small. The last condition holds for $`C_3`$ sufficiently large. It gives covering radius at most $1.47$ in the ambient sup norm inside the real relation span.

Since $T-1\mid Q$, the [prescribed-count center construction (3)](from-injectivity-to-full-coverage-with-prescribed-binary-digits.md#integer-filling-at-a-prescribed-count) also applies. Its projected coordinate lengths are at most $2\sqrt{jH}$ from the same increment bound. The projected lattice of zero-sum integer vectors has covering radius at most $4\pi\sqrt{jH}\lt0.013$ in the projected zero-sum space. Thus the integral center $Y$ of count $t$ gives every target in (6) a real preimage within $0.013+0.001+0.01=0.024$ of the half vector. An integral preimage exists by monic division. Its difference from the real preimage belongs to the relation span. Subtracting an integral relation within $1.47$ of that difference gives an integral preimage within $1.494$ of the half vector, hence binary. Its count is $t$. This proves (6).

## Small representatives of real cosets

Choose a second integral polynomial $S=P U$, nonzero of degree below $2d$ with $`\ln\|S\|_1\ll\ln(2d)`$. Apply Minkowski to the first $d$ shifts of $P$, of log covolume $O(L)$ by the simple Vandermonde bound. Then $U$ is coprime to $P$, so $S'(\alpha)\ne0$. Both $G(x)$ and $S'(x)$ are nonzero modulo $p$. Indeed for $R=G,S'$ the nonzero absolute norm of $R(\alpha)$ is at most

~~~math
                         e^{H\deg R}\|R\|_1^d\le e^{O(E)}\lt p
~~~

by the lower bound on $\ln p$ with $C$ sufficiently large.

Let $`I=I_a`$, $N=p^a$ and put

~~~math
       \eta=\frac{0.005}{j\|G\|_1\max(1,\|S\|_1)^{j-1}},\qquad
       n=m-k-2jd-d .
~~~

We have $\ln(1/\eta)\ll j^2\ln(2d)$ and $n\ge m/2\ge d$ by increasing $`C_2`$. Indeed $\ln(E/H)\ll\ln(2d)$, so the hypothesis $`\ln V_m\ge a\ln p+C_2 E`$ implies $`m\ge C_3 E/H`$ with $`C_3`$ as large as necessary. Also $`\ln V_n\ge\ln V_m-O(E)`$.

We claim that **every real coset** in $(O\otimes\mathbb R)/I$ has a representative given by a real polynomial of degree below $n+d$ and coefficients bounded in modulus by $\eta$. Moreover each integral coset contains at least $`V_m e^{-O(E)}/N`$ distinct elements of $O$ with such representatives.

For the proof take $Z$ to be the image of $[-1/2,1/2]^n$ by reduction modulo $P$ in the power basis, with $O$ of covolume one. Use the [uniform binary count (1)](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums). Translating a half-open unit cube by each distinct binary reading gives disjoint cubes inside a translate of $2Z$, since the first $d$ coordinates map to a basis. For $\delta=\eta/(d+1)$ this yields

~~~math
          \mathop{\mathrm{vol}}(\delta Z)
              \ge(\delta/2)^d V_n e^{-O(L)}
              \ge V_m e^{-O(E)}.
~~~

Average the number of points of $I$ in translates of $\delta Z$ over a fundamental cell. Subtract a fixed point of a translate attaining at least the average. This gives a set $D\subset I\cap 2\delta Z$ containing zero of size at least $`V_m e^{-O(E)}/N>1`$, increasing $`C_2`$ if needed.

Choose any nonzero $u\in D$. Multiplication by $u$ is invertible on $O\otimes\mathbb R$ since $u$ is a nonzero field element. Thus $u,\alpha u,\ldots,\alpha^{d-1}u$ form a real basis lying in $I$. Round the coordinates of any coset representative in that basis to the nearest integers and subtract the corresponding vector. The result is in the same coset and has basis coordinates of magnitude at most $1/2$. Since $u$ has a polynomial representative on $n$ sites of coefficient bound $\delta$, the rounded remainder has one on $n+d$ sites of bound $d\delta/2$. Adding any element of $D$ increases the bound by at most $\delta$. For an integral coset these sums are distinct elements of $O$, proving the claim.

## Correcting one Taylor coefficient at a time

Use the integral center $Y$ of (6). We will construct a real polynomial

~~~math
                   B=\sum_{i=0}^{j-1} S^i b_i
~~~

with each $`b_i`$ supported on the first $n+d$ sites and of coefficient bound $\eta$. We require an integral polynomial $`A_j`$ with $`B\equiv A_j\bmod P^j`$ over the reals and $`Y+G A_j`$ satisfying (4). The point of the real cosets is to enforce integrality and prescribe a derivative in the same step.

First choose $`b_0`$ to represent an element $`u_0\in O`$ in the class modulo $I$ specified by

~~~math
                   Y(y_a)+G(y_a)u_0(y_a)=t_0\bmod p^a .
~~~

Here $`u_0(y_a)`$ means the image of $`u_0`$ in $O/I$. The class exists because $`G(y_a)`$ is a unit. We have at least $`V_m e^{-O(E)}/N`$ choices of $`u_0`$ by the preceding claim. Let $`A_1`$ be any integral representative of $`u_0`$. Then $`b_0\equiv A_1\bmod P`$.

At step $1\le i\lt j$ suppose the partial sum $`B_i=\sum_{h\lt i} S^h b_h`$ is $`A_i+P^i W_i`$ with $`A_i`$ integral and $`W_i`$ real. Assume $`Y+GA_i`$ meets (4) through order $i-1$. For an integral polynomial $c$ the change $G S^i c$ vanishes to order at least $i$ in Taylor coordinates modulo $p^a$ at $`y_a`$, since $`S(y_a)=0\bmod p^a`$. Its coefficient of order $i$ is

~~~math
                       G(y_a)S'(y_a)^i c(y_a)\bmod p^a .
~~~

Thus choose $c(\alpha)\bmod I$ to give the desired correction at order $i$. In $O\otimes\mathbb R$ choose $`b_i`$ of the required size representing the real coset

~~~math
                c(\alpha)-W_i(\alpha)/U(\alpha)^i + I .
~~~

Here evaluation of real polynomials at $\alpha$ means reduction modulo $P$ in $O\otimes\mathbb R$, and $U(\alpha)$ is invertible there. For some integral polynomial $`c_i`$ with $`c_i(\alpha)-c(\alpha)\in I`$ we now have

~~~math
              W_i+U^i b_i\equiv U^i c_i\bmod P .
~~~

Consequently $`B_{i+1}\equiv A_i+S^i c_i\bmod P^{i+1}`$. Take $`A_{i+1}=A_i+S^i c_i`$. This achieves exactly the desired correction while preserving all earlier orders.

At the end $`GB\equiv G A_j\bmod Q`$ since $A\mid G$ in (5). The polynomial $GB$ fits on $m$ sites by the definition of $n$, and has coefficient bound at most $`j\|G\|_1\max(1,\|S\|_1)^{j-1}\eta=0.005`$. Its remainder is integral and vanishes at one. By (6) a binary $F$ of the prescribed count represents $`Y+G A_j`$ modulo $Q$. Their difference is an integral multiple of $P^j$, so all Taylor coefficients of order below $j$ agree at $`y_a`$ modulo $p^a$. Finally

~~~math
                         F(\alpha)=Y(\alpha)+G(\alpha)u_0 .
~~~

These values are distinct across the choices of $`u_0`$. This proves (3)–(4) and the claimed simultaneous separation.
