# A linear mask above the half power without a degree hypothesis

## All minimizing units

Take a nontorsion algebraic unit $\alpha$ minimizing the ordinary binary count at width $n$ among all nontorsion units. Write $d=[\mathbb Q(\alpha):\mathbb Q]$. For integer sites $I\subseteq[0,n)$ write

~~~math
 A_I=\left\{\sum_{i\in B}\alpha^i:B\subseteq I\right\},\qquad
 S_I=\ln|A_I|,\qquad Q_I=2S_I-\ln|A_I+\alpha^n A_I|.
~~~

Omit subscripts for the full interval, and put $s=S/n$ and $L=\ln(1/s)$. The result also holds at any prime input with the same binary partition through $2n$, including the [ordinary minimum at the enlarged prime size](../2026-12-23/a-supporting-line-at-every-ordinary-minimum.md#a-single-polynomial-and-its-quotient-volume).

**Theorem.** Fix $\epsilon>0$. There is a $\delta>0$ such that at every sufficiently small $s$ a mask $I$ satisfies

~~~math
 \boxed{\begin{aligned}
       |I|&\ll_\epsilon S+s^{-1/2-\epsilon}Q,
       \\ S-S_I+|Q-Q_I|&\ll_\epsilon s^\delta Q .
 \end{aligned}}                                                       \tag{1}
~~~

In particular $Q/S\ll s^\beta$ with **any fixed $\beta>1/2$** gives an $`O_\beta(S)`$ mask. There is no restriction on the degree, the log measure of the unit, or $\ln n$ in terms of $1/s$. The hypothesis for this last conclusion uses the loss at the given unit even when the minimum at $2n$ is attained elsewhere.

The additional size term in (1) is linear in $Q$. The [earlier square root estimate](../2026-12-23/the-size-of-a-sparse-subset-in-terms-of-the-two-block-loss.md#a-bound-linear-in-the-log-count-at-small-losses) gives $`O_\epsilon(s^{-\epsilon}\sqrt{nQ/L})`$ for this term. The [degree-dependent bound](iterating-residue-class-projections-inside-the-optimizing-lattice.md#degree-control-down-to-any-fixed-power) works for every fixed $\beta>0$ when $d\ln(2n)=o(S)$.

## Choosing the suffix

Let $e=\min(\epsilon/3,1/40)$. We first dispose of two ranges.

* If $Q\le s^2 S$, the earlier square root estimate at parameter $e$ gives (1) with $O(S)$ sites.
* If $Q\ge s^e S/4$, use the [weighted selection (8)](../2026-12-23/keeping-the-ordinary-count-on-a-sparse-binary-subset.md#a-weighted-choice-closer-to-the-square-root) at parameter $e$. Its size is $`O_e(n s^{1/2-e})=O_e(Qs^{-1/2-2e})`$.

In both cases the power saving on the log count deficit and the loss is part of the cited estimates. Otherwise set

~~~math
                  w_0=\lceil Q s^{-1-e}\rceil .
~~~

We have $`w_0\le n/4+1`$ and $`n/Q<s^{-3}`$. Take $`M_v`$ to be the greatest-rank optimizing lattice at price $u=\ln\sqrt2$ and width $v$, with

~~~math
 C(v)=\min_{M\subseteq\Lambda_\alpha(v)}
          \{\ln\det M+u(v-\mathop{\mathrm{rank}} M)\},\qquad
 k(v)=v-\mathop{\mathrm{rank}}M_v .
~~~

Here $`\Lambda_\alpha(v)`$ is the integer relation lattice on the first $v$ powers. Write $`G_v`$ for the monic gcd of the rows when the optimizer is nonzero, with log measure $`H_{G_v}`$. Put $`X=S-nH_{G_n}`$. The [native estimates (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) give $1\ll X\ll Q$.

Use the [prefix rank estimate (1)](../2026-12-23/prefix-rank-at-an-ordinary-minimum.md#one-bound-for-every-longer-prefix-of-the-same-word) with first length $`w_0`$. Its parameter $`\min(1/s,w_0s/X)`$ is at least a constant times $s^{-e}$. In particular $`w_0\ge X/s`$ for small $s$. For some absolute $\gamma>0$, throughout $`w_0\le v\le n`$,

~~~math
                          k(v)L\ll_e s^{e\gamma}Q .                   \tag{2}
~~~

The [shorter width bounds (3)–(4)](../2026-12-23/prefix-rank-at-an-ordinary-minimum.md#the-cost-of-roots-added-at-a-shorter-width) at the same input give, writing $`S_v`$ for the log count on $[0,v)$,

~~~math
      S_v/v\asymp s,\qquad
      0\lt X_v=S_v-vH_{G_v}\ll X,\qquad
      1\ll Y_v=C(v)-vH_{G_v}\ll X_v .                                \tag{3}
~~~

The last comparison uses the native estimates at $v$. The codimensions are nonincreasing by the two shift inclusions and are $`o(w_0)`$ by (2). Choose $`w\in[w_0,2w_0]`$ with $k(w)=k(w+1)=D$. The consecutive-width argument gives $`M_w`$ equal to the full lattice of fitting multiples of $`G=G_w`$, a monic unit polynomial of degree $D$.

## A sparse start and a single extension

Set $`b=S_w/w`$. Apply the [weighted selection before the minimizing rank substitution](keeping-the-two-block-loss-on-a-linear-number-of-binary-sites.md#starting-the-induction-and-returning-to-the-prime), now with parameter $e$. As in that argument, its inputs are $`Y_w\le48 S_w`$, the shorter lattice bounds $`C(l)\le lH_G+Y_w`$ for $l\le w$ from [monotonicity above the fitted measure](../2026-12-23/a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#the-early-lattice-and-the-error-scale), and the codimension at $w$. The result is a mask $J\subseteq[0,w)$ with

~~~math
 \begin{aligned}
 |J|&\ll_e w b^{1/2-e}\ll_e Qs^{-1/2-2e},
 \\ S_w-\ln|A_J|&\ll_e D\ln(1/b)+Y_w b^{e/4}
                              \ll_e s^\delta Q
 \end{aligned}                                                       \tag{4}
~~~

for some $\delta>0$ by (2)–(3). The [growing penalty bound (1)](../2026-12-23/a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#a-bound-for-one-recurrence) gives $`\ln\det M_w\le C(w)\le S_w+O(b^{1/20}X_w)`$. Therefore the log number of binary readings of the mask modulo $`M_w`$ is at least $`\ln\det M_w-O_e(s^\delta Q)`$, decreasing $\delta$ if needed.

Translate this mask to the last $w$ sites. We check the slope input for the [suffix extension (6)](keeping-the-two-block-loss-on-a-linear-number-of-binary-sites.md#enlarging-one-suffix). Let $`F_l`$ be the log covolume of the fitting multiples of $G$ at length $l$, so $`F_w=\ln\det M_w`$. For $`w\le l<n`$,

~~~math
                 F_{l+1}-F_l\le F_w/(w-D)\ll s.
~~~

The increments are nonincreasing by orthogonalizing successive translates, and the final bound uses (2)–(3). Thus the extension uses $`p=C_1s`$ with a sufficiently large absolute $`C_1`$. In its backward determinant test the log change due to $`F_n-F_w`$ is $O(ns)$, so $O(S)$ added sites suffice. The log count modulo $`M_n`$ is at least

~~~math
                 \ln\det M_n-O_e\big(s^\delta Q+
                          D\ln(\mathrm e n/D)+DL\big)
                  \ge \ln\det M_n-O_e(s^\delta Q).
~~~

Here we again decrease $\delta$, using $`n/Q<s^{-3}`$, (2), and monotonicity of $z\ln(\mathrm e n/z)$ for $`0<z\le n`$.

The [final ternary comparison](keeping-the-two-block-loss-on-a-linear-number-of-binary-sites.md#starting-the-induction-and-returning-to-the-prime) applies with $k(n)\le D$. It gives the first deficit in (1), since on passing from the binary readings modulo $`M_n`$ to those at $\alpha$ the largest fiber has log size at most $`\ln\det M_n-S+O_e(s^\delta Q)`$. The [two-block fiber estimate (7)](../2026-12-23/keeping-the-ordinary-count-on-a-sparse-binary-subset.md#consequences-for-the-loss) then yields the second deficit. This also proves (1) for any mask maximizing $`S_I`$ within the resulting size bound.
