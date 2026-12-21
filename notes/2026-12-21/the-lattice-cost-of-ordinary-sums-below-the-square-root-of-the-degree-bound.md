# The lattice cost of ordinary sums below the square root of the degree bound

## A comparison at the original width

Use the first $n$ powers of $x$ starting at power zero. Allow any nontorsion algebraic unit, or $x$ of order at least $n$ in the prime field of order $p$ with $n=\lceil\log_2p\rceil$. Let $Y_n$ count the distinct sums of subsets of those positions and set

~~~math
    S=\ln Y_n,\qquad s=S/n,\qquad L=\ln(1/s),\qquad
    f(n)=\left(\frac{\ln\ln n}{\ln n}\right)^3.
~~~

Use natural logarithms. For $a>0$ let

~~~math
    C_a(n)=\min_{M\subseteq\Lambda_n}
      \{\ln\det M+a(n-\mathop{\mathrm{rank}}M)\},\qquad \det 0=1,
~~~

where $\Lambda_n$ is the lattice of integer relations among the powers, with Euclidean covolumes in the spans. Write $k_a(n)$ for the codimension of a greatest-rank minimizer. Set $u=\ln\sqrt2$. Let $F$ be the primitive positive-leading gcd of the minimizing rows at $u$, $H=\ln M(F)$ and $X=S-nH$. The [full gcd comparison](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd) gives $0<X\le S$ and $C_u(n)-nH\asymp X$ at small $s$.

Write $h_n$ for the least positive log measure of a unit of degree at most $n$. Take $s$ sufficiently small and an integer

~~~math
                t_0\le t\le c\min\{s^{-1/5},h_n/s^2\}
~~~

with absolute constants $t_0$ sufficiently large and $c>0$ sufficiently small. Uniformly for $10^4s\le a\le u$, we have

~~~math
 \boxed{\begin{aligned}
        k_a(n)&\ll\frac{X}{L\sqrt t},
        \\ S-C_a(n)&\le C\frac X{\sqrt t}
                       \left(1+\frac{\ln(S/X)}L\right).
 \end{aligned}}                                                       \tag{1}
~~~

In particular, if $s=o(\sqrt{f(n)})$, all the Rényi entropies of the ordinary fair-bit sum, from log support through negative log peak, are $S+o(S)$. In this regime (1) holds at the original width regardless of how the ordinary rate changes on doubling. A further [consequence for random subsets](#a-transform-of-random-subset-tests) gives both signs of a real moment parameter.

## A short extension from consecutive equal codimensions

The [binary comparison and nesting](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) give $S/2\le C_u(n)\le48S$. Every minimizer at parameter $a$ and width $w\le n$ embeds by padding into the one at $u$ and width $n$. In the prime case use the [exact lift (2)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word) to a nontorsion unit $\alpha$ reducing to $x$. In the native case put $\alpha=x$. The minimizing lattices under consideration are identical at the lift and the original reading. We keep $S$ at the original reading throughout. First suppose the exponent gcd of the minimal polynomial of $\alpha$ is one.

For $n/2\le w\le n$ the greatest-rank minimizers at $a$ are nonzero since $C_a(w)\le C_u(n)<aw$. Here monotonicity in width follows by intersecting with the hyperplane omitting the last coordinate. The codimensions decrease weakly by shifting, and are at most $48S/a<n/100$. Let $w$ be the last width below $n$ with $k_a(w)=k_a(w+1)=D$. Such a width exists in this interval and $n-w\le D+1$. The [consecutive-width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives at $w$ all fitting multiples of a primitive polynomial $J$ of degree $D$. It vanishes at $\alpha$ and contains $F$ as a divisor. Use the notation $D_w(J)$ and $E_J$ of the [determinant comparison](keeping-a-single-root-through-many-prime-strides.md#a-determinant-comparison).

Jensen on the shifts gives $H_J\le 48S/(w-D)\le100s$. Thus $J$ is monic with unit constant term up to sign. By nesting, every active extreme coordinate added through width $n$ costs at least $H$ by the same leading-coefficient estimate on the orthogonal quotient. An inactive coordinate costs $a\ge H$. Consequently

~~~math
  (a-H)D+(w-D)(H_J-H)+E_J(w-D)
       = C_a(w)-wH\le C_u(n)-nH\ll X .                              \tag{2}
~~~

The ordinary disjoint block estimate at $w$ first gives $D\ll S/L$ using $D_w(J)\le48S$ and $D\le n/100$. Apply it again at width $\lfloor D/\sqrt{s}\rfloor\le w$, where the linear term is $O(D\sqrt{s})$. We obtain $DL\ll E_J(w-D)$. In particular

~~~math
                   D+E_J(w)\ll X                                    \tag{3}
~~~

by subadditivity.

Apply the [determinant comparison (2)](keeping-a-single-root-through-many-prime-strides.md#a-determinant-comparison) at width $w$, with input $J$, size bound $C_0 X$ and rate parameter $C_2s$, choosing the fixed $C_2$ sufficiently large after $C_0$. The allowable range for $t$ follows by decreasing $c$ since $h_w\ge h_n$. Mark $\alpha$. This gives $B\mid J$ vanishing at $\alpha$ and hence at the original reading, with $R=J/B$ and

~~~math
     d_B\ll X/(L\sqrt t),\qquad
     D_w(B)+c_1 E_R(w)\le D_w(J)+O(X/\sqrt t).
~~~

All fitting shifts of $B$ give a trial at $a$, so $D_w(J)+aD\le D_w(B)+a d_B$. Since $E_R(w)\gg d_R L$ by the same disjoint blocks, we get

~~~math
             k_a(n)\le D\ll X/(L\sqrt t).
~~~

The [projected cube upper bound (5)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) at $w$, followed by at most $D+1$ additional bits, yields

~~~math
  S\le D_w(J)+D\ln2+\tfrac12\ln\binom wD+(D+1)\ln2
           \le C_a(n)+O(D\ln(en/D)).
~~~

Here the sum of the absolute maximal minors of an orthogonal projection onto $D$ coordinates in orthonormal coordinates is at most $\sqrt{\binom wD}$ by Cauchy–Binet. The bound on $D$, monotonicity of $y\ln(en/y)$ for $y\le n$, and $\ln t=O(L)$ give (1).

## When the marked polynomial is a substitution

Write the minimal polynomial of $\alpha$ as $P(T^m)$ with $m$ maximal. The polynomial $P$ is irreducible with exponent gcd one and vanishes at $\gamma=\alpha^m$. Split the $n$ positions into classes modulo $m$, of lengths $n_i$ equal to $\lfloor n/m\rfloor$ or $\lceil n/m\rceil$. Here $m\le\deg F\ll S/L$ by the full gcd comparison. At $\alpha$ the kernel splits as the orthogonal direct sum of those at $\gamma$ on these lengths, by independence of $1,\alpha,\ldots,\alpha^{m-1}$ over $\mathbb Q(\gamma)$. The greatest-rank minimizer splits as well. Inclusions give one containment by nesting. For the other, the projection of a minimizing lattice into any summand lies in that summand's greatest-rank minimizer by the [contraction argument](../2026-12-19/lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md). A nonzero projection off its span would contract an orthogonal quotient of log determinant at most $a$ per dimension to a lattice with strictly larger log determinant per dimension.

Denote the costs on the summands by $C_{a,i}$. Monotonicity and subadditivity give

~~~math
     C_{u,i}\le 2 C_u(n)/m\le 200 s n_i,\qquad
     \sum_i C_{a,i}=C_a(n).
~~~

The gcd on every summand at $u$ has log measure at least $H$. Indeed a row $V$ in the summand gives $T^i V(T^m)$ divisible by $F$. Since $F(0)\ne0$, taking the polynomial gcd over such rows gives $F\mid F_i(T^m)$, where $F_i$ is the summand gcd. Substitution preserves measure. Thus $X_i=C_{u,i}-n_i H\ge0$ and $\sum X_i\ll X$.

Repeat the preceding argument on each summand with the same $s,L,t$ and with $X_i$ on the right of (2) and (3). For clarity, $200s n_i$ replaces $48S$ in locating the last equal pair, so the codimensions there are at most $n_i/50$ and $H_J\le 500s$. The determinant comparison still applies with larger absolute constants and $h_w\ge h_n$. This gives degrees $D_i\ll X_i/(L\sqrt t)$ and the log count on each summand is at most $C_{a,i}+O(D_i\ln(en_i/D_i))$. Every original reading is determined by the list of summand readings, also after reduction at a prime. The codimensions add and

~~~math
       \sum_i D_i\ln(en_i/D_i)\le
                      \left(\sum_iD_i\right)\ln\frac{en}{\sum_iD_i}
~~~

by concavity. This proves (1) without the restriction on $\alpha$.

## A transform of random subset tests

Suppose $s\to0$ and $s^2/h_n\to0$. This includes $s=o(\sqrt{f(n)})$ by the [lower degree bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md) and bounded-degree finiteness. We can take $t\to\infty$ in (1). Since $X\ln(S/X)\le S/e$,

~~~math
              C_a(n)\ge (1-o(1))S\quad(10^4s\le a\le u).
~~~

The [scalar Fourier bound (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) with auxiliary integer $\lfloor1/s\rfloor$ and $a=\sqrt s$ gives negative log peak at least $(1-o(1))S$. Indeed the absolute characteristic factor for a fair bit at angle $y$ is at most $\exp(-(1-\cos y)/4)$. Fourier inversion and monotonicity in the coefficient of $1-\cos y$ give the claim. This proves the Rényi assertion by monotonicity. Also $C_u(n)-C_{\sqrt s}(n)\le u k_{\sqrt s}(n)=o(S)$, so $C_a(n)\sim S$ throughout the same range.

Fix $z>0$. Draw $V_i$ independently with masses proportional to $1,z,z$ at $0,1,-1$. For the resulting word let $P(V)$ be the probability that its sum on a uniformly random subset vanishes. For real $q$ define

~~~math
             \Psi(q)=-\ln\mathbb E P(V)^q .
~~~

Then for any fixed $0<c\le\ln(1+2z)/2$,

~~~math
         \boxed{\displaystyle
        \sup_{-1\le q\le c/s,\ q\ne0}
                \left|\frac{\Psi(q)}{qS}-1\right|\longrightarrow0.}  \tag{4}
~~~

To prove this, take $b=\lceil c/s\rceil$. We first extend the estimate $C_a(n)\sim S$ down to $a=(2+o(1))s$. For fixed $\delta>0$ sufficiently small, the minimizer at $(2+\delta)s$ on the first $\lfloor n/2\rfloor$ sites is nonzero. Indeed the zero lattice would cost more than $C_u(n)\sim S$. It uses both endpoints by [nesting under translation](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Its translates therefore activate all sites at width $n$. On each such site the projection of its coordinate vector off the minimizing span has squared length at most $1-e^{-2(2+\delta)s}$ by the coordinate quotient bound. Summing shows codimension $O(ns)$. Thus raising the parameter to $10^4s$ costs $O(ns^2)$. Now let $\delta$ decrease to zero and use the Lipschitz constant $n$ of the cost.

For integral $b$ the moment is the expected weighted count of words surviving $b$ independent random subsets, divided by $(1+2z)^n$. The [generating function estimate (5)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-generating-function-of-simultaneous-returns) gives

~~~math
                 \Psi(b)=b C_{\ln(1+2z)/b}(n)+o(n)\sim bS.
~~~

At the other endpoint, condition on the support $I$ of $V$. Its signs have the form $2B_i-1$ for independent fair bits. Flipping the bits in a uniform subset gives a fresh uniform binary word on $I$. The sum is unchanged exactly when the masked signed sum vanishes. Thus $P(V)$ is the probability of the realized binary reading on $I$, conditional on $I$. Its expected reciprocal given $I$ equals the number of different readings on $I$, at most $Y_n$. Hence $\Psi(-1)\ge-S$. Since $P(V)\ge 2^{-n}$, the function $\Psi$ is finite and concave on the whole real line by Hölder, with $\Psi(0)=0$. All the slopes from zero in (4) are between $\Psi(b)/b$ and $-\Psi(-1)\le S$.

For example $-\ln P(V)$ is within $\epsilon S$ of $S$ with probability tending to one. Its upper tail above $(1+\epsilon)S$ is at most $e^{-\epsilon S}$, and its lower tail below $(1-\epsilon)S$ is at most $e^{-(c\epsilon+o(1))n}$ by exponential Markov at $b$. This conclusion includes one random subset and is conditional only on the indicated rates. It gives no absolute lower bound on $s$.

## The full transition and the first slope

There is a further implication in this same regime. Use the lift above, let $\tau$ be the first slope there and $v=\sqrt{\tau}$. Suppose the [second alternative (2)](the-first-slope-and-the-extra-factors-at-shorter-widths.md#a-power-saving-or-an-additional-nontorsion-factor) is absent. Then

~~~math
    \sup_{q>0}
       \left|\frac{\Psi(q)}{\min\{q S,n\ln(1+2z)\}}-1\right|
                         \longrightarrow 0 .                          \tag{5}
~~~

Indeed $\tau\ge h_n$ by Jensen applied to the gcd, so $v/s\to\infty$. Also $\tau\le C_u(n)/n=O(s)$. The first alternative gives $C_v(n)-n\tau=o(n\tau)$ since the quantity $Y$ there is at most $n\tau$. As $C_v(n)\sim S$, this gives $\tau\sim s$. Below $\tau$ the zero lattice minimizes, and above $\tau$ through $u$ the cost lies between $n\tau$ and $C_u(n)$. Hence $`C_a(n)=\min\{na,S\}+o(S)`$ uniformly through $u$. Apply the generating function estimate at the single integer $b=\lceil\ln(1+2z)/s\rceil$ to conclude $\Psi(b)\sim n\ln(1+2z)$. For $0<q\le b$ use concavity as in (4). For $q>b$ use monotonicity of $\Psi$ and the zero word, which alone gives $\Psi(q)\le n\ln(1+2z)$. This proves (5). Thus a fixed relative failure of the full transition in this regime would force the specified cancellation by another nontorsion factor.

## A summable error for the ordinary dyadic minimum

Let $s_j$ be the minimum of $s$ over nontorsion units at $n=2^j$. These are also the [finite cyclic minima](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) with prime bit length $n^2$ for large $j$. Choose any minimizing unit at each width and let $\tau_j$ denote its first slope, the minimum log covolume per rank of a nonzero relation lattice. Fix $\epsilon>0$ and keep the indices

~~~math
       \mathcal I_\epsilon=\left\{j\ge 3:
               s_j\le\left(\frac{\ln j}{j}\right)^{3/2+\epsilon}
                            \right\}.
~~~

Omit finitely many initial indices throughout. Put $v_j=\sqrt{\tau_j}$. Then

~~~math
       \boxed{\displaystyle
         \sum_{j\in\mathcal I_\epsilon}
              \frac{(2^j s_j-C_{v_j}(2^j))_+}{2^j s_j}<\infty.}       \tag{6}
~~~

These terms therefore give a power series continuous on the closed disk. This also holds with $C_{v_j}(2^j)$ replaced by $2^j\tau_j$ if we omit the indices at which the [extra nontorsion factor in (2)](the-first-slope-and-the-extra-factors-at-shorter-widths.md#a-power-saving-or-an-additional-nontorsion-factor) occurs.

Indeed $\tau_j\le C_u(n)/n\le48s_j$ once $s_j$ is small. Also $\tau_j\ge H_G\ge h_n$ for the first-slope gcd $G$. On this index set $h_n\gg(\ln j/j)^3$ gives $h_n/s_j^2\gg(j/\ln j)^{2\epsilon}$. Thus $10^4s_j\le v_j\le u$ eventually, and we may choose $t\ge j^{2\kappa}$ for some $\kappa>0$ depending only on $\epsilon$. By the [two-block estimate (1)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept), $x_j=X/S\ll (s_j-s_{j+1})/s_j$. Hence (1) bounds the summand by

~~~math
              O\left(j^{-\kappa} x_j
                   \left(1+\frac{\ln(1/x_j)}{\ln(1/s_j)}\right)\right).
~~~

For $x_j<j^{-2}$ the term is summable by monotonicity of $x\ln(1/x)$ near zero. Otherwise the parenthesis is bounded. On $J\le j<2J$ the sum of $x_j$ over the retained indices is $O(\ln J)$ by telescoping log decreases and the lower bound $s_{2J}\ge h_{2^{2J}}$ when $s_{2J}$ is small. Summing over dyadic $J$ proves (6). The [first-slope comparison](the-first-slope-and-the-extra-factors-at-shorter-widths.md#the-quantity-charged-at-dyadic-minima) proves the final assertion by addition of summable errors.

The lower bound for $h_n$ alone does not guarantee that a hypothetical sequence with $s_j\to0$ eventually enters these sets. Equation (6) controls a discrepancy, and does not bound the sum of the logarithmic decreases of $s_j$.
