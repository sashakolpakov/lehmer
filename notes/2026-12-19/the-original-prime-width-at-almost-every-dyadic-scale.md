# The original prime width at almost every dyadic scale

The ordinary test compares $n$ bits at a prime with $n^2$ bits. The original problem has just $n$ bits in the prime. We prove that in the vanishing-rate case the two experiments have **exactly the same minimizing partitions** at every width in almost every dyadic band. Even on the exceptional bands we bound the possible improvement from modular collisions by an error summable over the band indices. This gives an Abel series using only minima taken at the original prime width.

## The two finite experiments

For a nonzero residue $x$ modulo $p$ let $Y_w(x)$ count the distinct readings of binary words of length $w$ on $1,x,\ldots,x^{w-1}$. The partition keeps track of which labeled words have equal readings. Put

~~~math
  t(w,b)=\min_{2^{b-1}\lt p<2^b,\ \mathop{\mathrm{ord}}_p(x)\ge b}
                    \frac{\ln Y_w(x)}w,\qquad
  s(w)=t(w,w^2),\qquad s_j=s(2^j).
~~~

Here $p$ ranges over primes and $b\ge w$. The [ordinary minimum theorem](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) identifies $s(w)$ for all large $w$ with the minimum over nontorsion algebraic units. Its argument uses only the width, with the dyadic restriction used for monotonicity of $s_j$. We call these algebraic readings native. In particular $s_j$ is eventually nonincreasing, and uniform exponential growth is equivalent to its positive limit.

**Theorem 1.** Suppose $s_j\to0$. There are an absolute integer $A\ge2$ and an absolute $c>0$ with the following properties. Write

~~~math
    T_j=\ln(1/s_j),\qquad \Delta_j=s_j-s_{j+A},\qquad
    \mathcal E=\{j:j\Delta_j s_j^{1/3}\ge c T_j\}.
~~~

For every sufficiently large $j\notin\mathcal E$, simultaneously for all integers $2^j\le w<2^{j+1}$ and **every** $b\ge w$,

~~~math
                   \boxed{\displaystyle t(w,b)=s(w).}                \tag{1}
~~~

The sets of minimizing partitions are identical, including all ties. The exceptional bands satisfy

~~~math
       \boxed{\displaystyle
          \sum_{j\in\mathcal E,\ j\ge J}\frac{T_j}{j s_j^{1/3}}
              \ll s_J,\qquad
          \sum_{j\in\mathcal E,\ j\ge J}\frac1j
              \ll \frac{s_J^{4/3}}{T_J}.}                            \tag{2}
~~~

In particular the exceptional **word lengths** have finite sum of $1/(w\ln w)$. Even including these bands,

~~~math
     \boxed{\displaystyle
        t(w,b)\ge s(w)-C\exp\left(-c\frac b w
                                      \frac{T_j}{\Delta_j}\right).}   \tag{3}
~~~

Use zero error at zero decrease. All statements concern minima as $p$ varies at a given bit length. The lower bound applies to each eligible pair individually.

## Comparing nearby widths before choosing the prime

Let $L_w(\alpha)=\ln Y_w(\alpha)$ at a nontorsion algebraic unit. For small $u=L_w(\alpha)/w$ use the full gcd $F$ at threshold $\lambda=\ln\sqrt2$, and put $H=\ln M(F)$, $X=L_w(\alpha)-wH$. Write $D$ for the codimension of the minimizing lattice at this threshold. The [two-block estimates (1) and (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) give

~~~math
 \begin{aligned}
   2L_w(\alpha)-L_{2w}(\alpha)&\gg X>0,\qquad
    D\ln(1/u)\ll X,
    \\ \deg F+E_F(w)&\ll X,\qquad 0\lt H\le u ,
 \end{aligned}                                                       \tag{4}
~~~

where $E_F$ is the log shift volume minus its linear measure term. For every integer $0\le v\le w$,

~~~math
                      L_v(\alpha)\le vH+CX.                          \tag{5}
~~~

Indeed the [recurrence bound (8)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) at $v\ge\deg F$ gives this by monotonicity of $E_F$ and $\ln(1+y)\le y$. For shorter words use $v\ln2$.

Now take $2^j\le w<2^{j+1}$. At a minimizing unit of width $2^{j+1}$, (4) bounds $X$ there by $O(2^{j+1}(s_{j+1}-s_{j+2}))$. Apply (5) to obtain

~~~math
              s(w)\le s_{j+1}+C(s_{j+1}-s_{j+2})\le C' s_j .         \tag{6}
~~~

Conversely start from **any** unit of small rate $u$ at $w$ and concatenate to length $2^{j+A}$. Each complete pair of blocks of length $w$ saves at least $c_0 X$ over the linear cost at rate $u$, by (4). There is at most one additional whole block and a final block shorter than $w$ which costs at most $CX$ above that rate by (5). Taking $A$ sufficiently large and fixed, the pairs absorb this error, leaving

~~~math
                      s_{j+A}\le u-c_1 X/w .                         \tag{7}
~~~

In particular at $u=s(w)$ we get $X/w\ll\Delta_j$. For any such small $u$ the degree $d$ of the unit satisfies

~~~math
                d\ll X\,u^{1/3}/\ln(1/u).                             \tag{8}
~~~

This uses [the shorter-width proof of (6)](long-blocks-and-all-prime-strides-outside-sparse-drop-windows.md#every-factor-is-charged-to-the-short-excess) at $\lceil X/u\rceil\le w$. Its only inputs here are (4) and divisibility of $F$ by the minimal polynomial.

## A modular improvement must be small

Consider any eligible pair at $b\ge w$ for which $\sigma=(\ln Y_w(x))/w\le s(w)$. We give the details since the required precision depends on the **decrease** of the rate.

For the kernel $\Lambda$ of integer relations on the $w$ positions, write

~~~math
      C_t=\min_{M\subseteq\Lambda}
         \big((w-\mathop{\mathrm{rank}}M)t+\ln\det M\big)
~~~

using covolumes in the spans and the greatest-rank minimizer $M_t$. Let $D$ be its codimension at $t=\lambda$. By [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), $C_\lambda\le48w\sigma$ and $1\le D\le C_\lambda/\lambda$. Indeed a full rank lattice would cost at least $\ln p$. Put

~~~math
                         U=\frac{\ln p}{5D}.
~~~

There is a nontorsion unit $\alpha$ reducing to $x$ with the same minimizing lattices through threshold $U$ on every subset of the $w$ sites.

To check this use [the proof of the lifting lemma (12)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#before-saturation-in-the-prime-field). Take a small fixed $0<v<(\ln2)/3$. We have $C_v\le C_\lambda<wv/4$ eventually. In the step bounding the cost at threshold $U$ use $M_\lambda$ as trial at $w$, then pad it up to $w+D$. This costs at most $C_\lambda+2DU<\ln p$. The initial codimension at $U$ is at most $D$ by nesting. The rest of the argument applies unchanged. Equal successive codimensions give the shift lattice of a polynomial with a factor vanishing at $x$. The small threshold $v$ still excludes cyclotomic factors vanishing there by the cycle bound in the lemma, since the order is at least $w$. The factor chosen in the proof divides the rows at threshold $U$ and hence at every lower threshold.

On any $m$ sites, one modular fiber splits into at most

~~~math
                  \exp\big(Cm(1+U)e^{-2U}\big)                       \tag{9}
~~~

native fibers. Indeed project off the span of the minimizing lattice on this mask at $U$. The projection of the modular kernel scaled by $e^{-U}$ is weakly stable, meaning every sublattice has determinant at least one. This follows by lifting any projected sublattice and testing optimality. The scaled differences from one word in the fiber are lattice points of norm at most $\sqrt m e^{-U}$. Equal projections give equal native readings. By the [stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) with variance $c_2/(2U)$, where $c_2$ is its exponent constant, the log Gaussian sum is at most $-m\ln(1-e^{-2U})$. Removing the weight in this ball costs at most $mU e^{-2U}/c_2$ in the logarithm. This proves (9).

Write $u=L_w(\alpha)/w$. By (9) and $U\gg1/s_j$,

~~~math
             s(w)\le u\le\sigma+C e^{-U}\le s(w)+C e^{-U}
                          \ll s_j .
~~~

The native codimension at $\lambda$ is precisely $D$. From (4), (6) and (7),

~~~math
              D T_j\ll X\ll w(\Delta_j+e^{-U}).
~~~

Since $w e^{-U}/D=(5w/\ln p)Ue^{-U}=o(1)$, the last error is absorbed, giving

~~~math
 \boxed{\displaystyle
     D T_j\ll X\ll w\Delta_j,\qquad
     U\gg\frac{b T_j}{w\Delta_j},\qquad
     d\ll w\Delta_j\,s_j^{1/3}/T_j .}                                \tag{10}
~~~

The last bound uses (8). This proves (3). In fact (9) holds on every mask with this improved lower bound on $U$.

## Exact comparison and the exceptional set

Outside $\mathcal E$ both (10) and the native bound from (6)–(8) give $d\ln w\le C c w$. Reduce $c$ sufficiently. A difference of two width-$`w`$ words with nonzero value at the unit then has absolute norm bounded by

~~~math
                       w^d\exp(wu)<2^{w-1}\lt p ,
~~~

since the log measure of the unit is at most $H\le u\ll s_j$. Thus reduction preserves the labeled partition exactly. In particular any modular pair with $\sigma\le s(w)$ must have a native minimizing partition.

For the reverse inclusion take **any** native minimizing unit. The same degree estimate gives a reducing root of order at least $b$ at some prime of bit length $b$, for every $b\ge w$. Here we need the small constant version of the [uniform prime argument (17)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment). We spell out the uniformity.

Let $K$ be the field of the unit and $\mathfrak D$ its absolute discriminant. Hadamard on the Vandermonde determinant gives $\ln\mathfrak D\le d\ln d+2du$. Thus $\ln(\mathfrak D d^d)\le C'c b$ for large $j$. Apply [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2) to $K/K$ at $Z=2^b$ and $Z/2$. The relative error is bounded by an absolute constant times

~~~math
         \exp\left(-c_3\frac{\ln Z}{\ln(\mathfrak D d^d)}\right)
                       +\exp\left(-c_3\sqrt{\frac{\ln Z}{d}}\right).
~~~

Both terms can be made uniformly small by fixing $c$ small enough. In the case of an exceptional real zero $\beta$ with subtractive correction, put $a=1-Z^{\beta-1}$, and put $a=1$ otherwise. The difference of the main terms is $\gg aZ/\ln Z$ and each endpoint main term is $O(aZ/\ln Z)$, as in the cited argument. For the subtractive case this follows from the derivative $(1-t^{\beta-1})/\ln t$ on the upper half and the integral from $Z^\beta$ to $Z$ for the endpoint when $\beta\ge1/2$. Thus differencing still gives $\gg aZ/\ln Z$ prime ideals. The bound (1.4) gives

~~~math
   a\gg \big(d^d\ln\mathfrak D+\mathfrak D^{1/d}\big)^{-1}
       \gg Z^{-1/4}
~~~

by taking $c$ small. Higher degree prime ideals contribute $O(d\sqrt Z)$, so there is a degree-one prime. The reduction of the unit there cannot have order $1\le i<b$, since the nonzero norm of its $`i`$th power minus one has absolute value at most $2^d e^{iu}<2^{b-1}$. The partition is preserved by the preceding norm bound. This proves (1) and both inclusions of partition sets.

Finally $\sum_{j\ge J}\Delta_j\le A s_J$ by telescoping. The definition of $\mathcal E$ gives the first bound of (2), and monotonicity gives the second. Summing $1/(w\ln w)$ within one band costs $O(1/j)$.

## Primes just large enough to hold the minimizing set

We can also approach the smallest possible modulus. Extend $t(w,b)$ to $b<w$ by requiring order at least $\max(w,b)$. Define

~~~math
     \eta_j=\frac{1+\ln\ln T_j}{T_j},\qquad
     \mathcal E_*=\{j:j\Delta_j s_j^{1/3}\ge T_j s_j^{7/6}\}.
~~~

**Theorem 2.** Assume $s_j\to0$. There is an absolute $`C_*>0`$ such that outside $`\mathcal E_*`$, for every sufficiently large $j$ and every $2^j\le w<2^{j+1}$, equality of the minima and the sets of minimizing partitions in (1) holds as soon as

~~~math
       \boxed{\displaystyle (b-1)\ln 2\ge(1+C_*\eta_j)w s(w).}         \tag{11}
~~~

There is also a lower bound at **each** prime, without a bit length restriction. On these same bands, for every prime $p$ and every $x$ of order at least $w$,

~~~math
    \boxed{\displaystyle Y_w(x)\ge
                \min\{\exp(w s(w)),\ p^{1/(1+C_*\eta_j)}\}.}          \tag{11a}
~~~

The log size of the minimizing set is $w s(w)$. Below $b\ln2<w s(w)$ no prime in the specified interval could hold that many distinct readings. The new exceptional set satisfies

~~~math
        \sum_{j\in\mathcal E_*,\ j\ge J}
              \frac{T_j}{j s_j^{1/6}}\ll s_J^{1/6}.                  \tag{12}
~~~

Indeed the summands on this set are at most $\Delta_j s_j^{-5/6}$. Integrate $y^{-5/6}$ over $[s_{j+A},s_j]$ and use overlap at most $A$ up to endpoints.

### First lift with a small margin

From now on take $`j\notin\mathcal E_*`$. By the [ordinary lower bound](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) $s_j\gg j^{-3}$, so

~~~math
       \Delta_j/s_j\le T_j/(j s_j^{1/6})
                   \ll T_j/\sqrt j=o(\eta_j).
~~~

By (6)–(7), $s(w)=s_j+O(\Delta_j)$. We first prove the lower bounds. Take any prime and multiplier with order at least $w$, $\sigma\le s(w)$ and $`\ln p\ge(1+C_*\eta_j)w\sigma`$. This includes every competitor at or below the native rate under (11). Put $v=\sqrt{s_j}$. The [low threshold and codimension estimates (4) and (11)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists) give

~~~math
       C_v\le(1+O(\eta_j))w\sigma,\qquad k_v\ll w\sigma/T_j ,
~~~

where $k_v$ is the codimension at $v$. Indeed the absolute Fourier average is at least the largest atom by Fourier inversion, and the negative log largest atom is at most the log support. Also $C_v<wv/4$ eventually. For $`C_*`$ large enough we have $C_v+2k_v\lambda<\ln p$. Apply the lifting lemma through $\lambda$. Using $M_v$ as trial gives

~~~math
       C_\lambda\le(1+O(\eta_j))w\sigma.
~~~

The same cost at the resulting native unit gives $u\le 2C_\lambda/w\ll s_j$ by binary comparison. Since $u\ge s(w)\sim s_j$, we also have $\sigma\gg s_j$. We need to improve this factor of two before using (8).

### Raising the threshold using the excess

For the native unit let $F,H,X$ be as in (4). The same [estimate (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives $C_\lambda-wH\gg X$. At $N=2^{j+A}$ we also have

~~~math
                      s_{j+A}\le H+C_4 X/N                           \tag{13}
~~~

with $C_4$ absolute for any fixed $A$, once $j$ is large enough in terms of $A$. To see this, let $f=\deg F$. The [angular width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
      E_F(N)-E_F(w)
                \ll f+\frac{1+\ln(N/w)}{\ln(w/f)}(E_F(w)+f).
~~~

Here the two angular maxima differ from the respective excesses by at most $f/2$ and the energy in that bound is at most twice the first maximum. By (4), $f/w\to0$, so for fixed $A$ the multiplier of $E_F(w)+f$ is eventually at most one. Now (4) and the recurrence estimate at $N$ give (13).

Choose $A$ large enough at the outset that the term $C_4 w X/N$ can be absorbed in

~~~math
             c_4 X\le C_\lambda-wH
                    \le O(\eta_j w s_j+w\Delta_j)+C_4 w X/N .
~~~

Thus $X\ll\eta_j w s_j$ and $D\ll\eta_j w s_j/T_j$. All the implied constants here are independent of $`C_*`$. With $`C_*`$ sufficiently large we can repeat the lifting argument using $M_\lambda$ as trial through

~~~math
                    U=\frac{\ln p-C_\lambda}{4D}\ge 2T_j .
~~~

Indeed $C_\lambda+2DU<\ln p$. The new native unit may be different, but the cost and codimension at $\lambda$ are unchanged. By (9) its rate satisfies

~~~math
                 u\le s(w)+O\big((1+U)e^{-2U}\big).
~~~

Consequently (4), (6), (7) give $D T_j\ll X\ll w\Delta_j+w(1+U)e^{-2U}$ for the **new** excess. Since $\ln p-C_\lambda\gg\eta_j w s_j$, the ratio of the error to $D$ is at most a constant times $U(1+U)e^{-2U}/(\eta_j s_j)=o(1)$. This gives $X\ll w\Delta_j$ and hence by (8)

~~~math
       d\ln w\ll w j\Delta_j s_j^{1/3}/T_j
                         \ll w s_j^{7/6}=o(\eta_j w s_j).
~~~

The log norm of every nonzero word difference is at most $d\ln w+w u\le w\sigma+o(\eta_j w s_j)<\ln p$, using (9) at the last lift. Therefore the modular partition agrees with the native one and $\sigma=s(w)$. This proves (11a), since a strict improvement on $s(w)$ must have $`\ln p<(1+C_*\eta_j)w\sigma`$.

Conversely every native minimizing unit already satisfies this degree bound by (7)–(8), with $u=s(w)$. Now $d\ln d=o(b)$ and $b\to\infty$ by (11) and the lower bound on $s_j$. The same prime ideal argument supplies a reducing root. Its order is at least $\max(w,b)$ because for every smaller positive $i$ we have $d\ln2+i u<(b-1)\ln2$, using (11) when $b<w$ and $u=o(1)$ otherwise. This proves Theorem 2.

## An Abel comparison at the original prime width

Take **only** the counts with the word as long as the prime bit length. Put

~~~math
  t_j=t(2^j,2^j),\qquad R_j=\min_{j_0\le i\le j}t_i,\qquad
  v_j=\ln(R_{j-1}/R_j),\quad \delta_j=\ln(s_{j-1}/s_j).
~~~

Use a sufficiently large fixed $j_0$. Then $v_j\ge0$. Uniform growth is equivalent to boundedness of $\sum v_j z^j$ as $z\uparrow1$. Indeed uniform growth implies a positive lower bound on $R_j$. If it fails then $s_j\to0$ and (1) gives $R_j\to0$. Monotone convergence and telescoping prove the assertion.

We can say more about replacing the whole series. Write $W_j=\ln(R_j/s_j)$. When $s_j\to0$ we have, for sufficiently large $J$,

~~~math
 \boxed{\begin{aligned}
       W_j&=0 &&(j\ge J,\ j\notin\mathcal E),
       \\ \sum_{j\ge J}\frac{|W_j|}{j}&\ll s_J^{4/3},
       \\ \sum_{j>J}(v_j-\delta_j)z^{j-J}&=W_J+o(1).
 \end{aligned}}                                                      \tag{14}
~~~

The last assertion holds as $z$ tends to one inside the unit disk with $|1-z|\le K(1-|z|)$ for any fixed $K$. In particular the two partial sums starting after an unexceptional $J$ are **equal** at every later unexceptional endpoint. The error in the power series comparison is additive even if both positive series diverge along the radius.

To prove this, at $w=2^j$ the argument of (10) works with $s_j-s_{j+1}$ in place of $\Delta_j$. Indeed (4) gives $X\ll w(u-s_{j+1})$ directly. Thus eventually

~~~math
       (s_j-t_j)_+\le C\exp\left(-\frac{c T_j}{s_j-s_{j+1}}\right)
                  \le s_j-s_{j+1}.
~~~

The first upper bound divided by $s_j$ is summable, since it is $O((s_j-s_{j+1})^2/s_j)=O(s_j-s_{j+1})$. In particular earlier prime minima through $j-1$ are at least $s_j$, treating finitely many initial positive values separately. Hence $R_j=s_j$ whenever (1) holds at this width. Also $R_j\ge s_{j+1}\ge s_j/2$ by containment of the shorter native word. Since $R_j\le\ln2$ we obtain $|W_j|\le T_j+O(1)$. The second assertion in (14) now follows from (2).

Finally $v_j-\delta_j=W_{j-1}-W_j$. The power series on the left of (14) is

~~~math
                zW_J-(1-z)\sum_{j>J}W_j z^{j-J}.
~~~

For $z$ in the indicated region the numbers $j|1-z||z|^{j-J}$ are uniformly bounded near one and tend to zero for each fixed $j$. Apply dominated convergence to the summable sequence $|W_j|/j$. Equivalently, the series $\sum_{j\ge J}W_j z^j/j$ has absolutely summable coefficients, and multiplying its derivative by $1-z$ gives zero in this limit.

When the limiting rate is positive both decrease series converge absolutely and their difference tends to $W_J-\ln(R_\infty/s_\infty)$ by telescoping. The missing estimate in the vanishing-rate alternative is a bound on the positive series itself. The small exceptional set in (2) controls the difference between the two experiments. It does not bound the decreases they share.
