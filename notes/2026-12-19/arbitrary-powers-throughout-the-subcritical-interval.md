# Arbitrary powers throughout the subcritical interval

Under a quantitative condition on the contracting conjugates, the log signed return series per site is smaller than every fixed power of the activity throughout every fixed fraction of the interval below the log Mahler measure. The exponential moments match the independent circle model to the same accuracy. This gives the Gaussian tail constant up to any fixed fraction of **half** the log measure.

## Assumptions and conclusions

Take a sequence of nontorsion algebraic units $\beta$ with $H=\ln M(\beta)\to0$ and set $T=\ln(1/H)$. Use the [contracting projection](../2026-12-18/the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#statement). In $\ell^2(\mathbb N_0)$ let $\Pi$ project onto the real span of the real and imaginary parts of $`(z^j)_{j\ge0}`$ over the conjugates with $|z|<1$. Set

~~~math
          v=\Pi e_0/\|\Pi e_0\|^2,\qquad
          v_0=1,\qquad \sum_{j\ge1}v_j^2=\frac1{e^{2H}-1}.
~~~

The norm identity follows from [the Blaschke product calculation](../2026-12-18/a-contour-shift-and-a-zero-interval-for-the-sparse-pressure.md#moving-the-endpoint-integral). A sufficient additional hypothesis for all the results is

~~~math
                    T\sup_{j\ge1}|v_j|\longrightarrow0 .             \tag{1}
~~~

More generally we only require a cutoff $a=a_H\ge0$ with $aT\to0$ such that for each fixed $K>0$,

~~~math
         H\sum_{j\ge1:\,|v_j|>a}\big(\cosh(KT v_j)-1\big)=o_K(T).      \tag{2}
~~~

In (1) use the supremum itself for $a$. Another sufficient case for (2) is $\sup_{j\ge1}|v_j|=o(1)$ and $H\sum_{j\ge1}v_j^4=O(H^\eta)$ for fixed $\eta>0$. Indeed take $a=T^{-2}$. There are $O(T^8 H^{\eta-1})$ terms above the cutoff and each costs at most $H^{-o(1)}$.

Let $I$ be any nonempty finite set of nonnegative exponents, $m=|I|$. Write $\theta_j$ for the phase at $\beta^j$ of a Haar character of $\mathbb Z[\beta]$. Put

~~~math
   X_I=\sum_{j\in I}\cos\theta_j,\qquad
   F_I(t)=\mathbb E e^{tX_I},\qquad
   D_0(t)=\frac1{2\pi}\int_0^{2\pi}e^{t\cos y}\,dy .
~~~

Let $Z_I(z)$ sum $`z^{|\mathop{\mathrm{supp}}w|}`$ over all signed words $`w\in\{0,\pm1\}^I`$ with $\sum_{j\in I} w_j\beta^j=0$.

**Theorem.** Under (2), for every fixed $0<\delta<1$ and integer $A\ge3$, at all sufficiently late units, uniformly in $I$ and $0<t\le(1-\delta)H$,

~~~math
 \boxed{\begin{aligned}
     0&\le\ln F_I(t)-m\ln D_0(t)\ll_{A,\delta} m t^A,
     \\ 0&\le\ln Z_I(t/2)\ll_{A,\delta} m t^A .
 \end{aligned}}                                                       \tag{3}
~~~

The same conclusions hold on the prime cycle under the transfer hypotheses below. The proof uses (2) directly. We do not derive it from the absence of signed relations of each fixed length.

## Iterating a contour shift

For a finite $`J\subseteq\{1,2,\ldots\}`$ define
$Q_J(b;t)=\mathbb E[\cos(b\theta_0)e^{tX_J}]/F_J(t)$ for positive integers $b$. Use the limiting exponential pressure $\mathcal P(t)=\lim_{n\to\infty}n^{-1}\ln F_{[0,n)}(t)$ and put $`m_H(\lambda)=\mathcal P'_+(\lambda H)`$.

Under (2) we have $`a_*=\sup_{j\ge1}|v_j|\to0`$. Otherwise a single coefficient bounded away from zero violates (2) at sufficiently large fixed $K$. Therefore $`H\sum_{j\ge1}v_j^4\le a_*^2/2=o(1)`$. The [fourth moment theorem (2)](../2026-12-18/the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#statement) gives $\mathcal P(H)=o(H)$. By convexity $m_H(\lambda_0)=o(1)$ at $\lambda_0=1-\delta/4$.

For $s>0$ the [contour comparison](../2026-12-18/a-contour-shift-and-a-zero-interval-for-the-sparse-pressure.md#moving-the-endpoint-integral) gives

~~~math
  0\le Q_J(b;t)\le
     e^{-bs}\frac{\mathbb E\exp(\sum_{j\in J} t\cosh(sv_j)\cos\theta_j)}
                   {F_J(t)} .
~~~

Indeed Fourier positivity gives the lower bound. Replace the observable by $e^{\mathrm i b\theta_0}$ by reflection and shift each angle by $\mathrm i s v_j$. This is translation by the same imaginary additive functional on the group, since $v$ is a real linear combination of real and imaginary parts of embeddings. The integral is unchanged by periodicity and analyticity. Taking absolute values gives the upper bound.

First raise the couplings on $|v_j|\le a$. Each log derivative is at most $m_H(t\cosh(sa)/H)$ by [monotonicity and the pressure derivative bound](all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character), filling the interval with the largest coupling. Then raise the other couplings using the bound one. Put $S=4AT$. For $0<s\le S$ and $t\le H$, use (2) at $K=4A$, $\cosh y-1\le y^2\cosh(y)/2$ and the squared norm of $v$ to get

~~~math
 Q_J(b;t)\le\exp\left(-bs+
          C s^2 m_H(t\cosh(sa)/H)+\varepsilon_H s\right),                         \tag{4}
~~~

Here $C$ is absolute since $Sa\to0$, and $\varepsilon_H\to0$ for fixed $A$. Indeed for $|v_j|>a$ use $\cosh(sv_j)-1\le(s/S)(\cosh(Sv_j)-1)$ by convexity. The total cost of these indices is at most $(s/S)o_A(T)=o_A(s)$ uniformly.

Choose $\kappa>0$ with $C\kappa\le1/4$. Take $s_0$ sufficiently large in terms of the fixed constants and $\delta$, and double $s_j=2^j s_0$ up to the first $s_q\ge S$. Define

~~~math
        \lambda_{j+1}=\frac{\lambda_j}{(1+s_j^{-2})\cosh(a s_j)}
                         \qquad (0\le j\lt q).
~~~

All the $\lambda_j$ stay above $1-\delta/2$ since the total logarithmic decrement is $O(s_0^{-2}+a^2S^2)$. We claim $m_H(\lambda_j)\le\kappa/s_j$. The start holds eventually by the fourth moment theorem. Given this at $j<q$, take $u=\lambda_j H/\cosh(a s_j)$. Equation (4) gives $Q_J(1;u)\le e^{-s_j/2}$, taking $H$ small enough that $\varepsilon_H\le1/4$.

By the [one-site pressure comparison (3)](all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character),

~~~math
         \mathcal P(u)/u\le \sup_J Q_J(1;u)+u/2 .
~~~

The forward secant from $\lambda_{j+1}H$ to $u$ and nonnegativity of the pressure give

~~~math
 m_H(\lambda_{j+1})
        \le(1+s_j^2)(e^{-s_j/2}+H/2)\le\frac{\kappa}{2s_j}.
~~~

The last step holds simultaneously since $s_j\ge s_0$ is large and $HS^3\to0$. This proves the claim. Now for $H^2\le t\le(1-3\delta/4)H$ we have $t\cosh(Sa)/H\le\lambda_q$ eventually. Use (4) at $s=S$ to obtain

~~~math
                   Q_J(b;t)\le e^{-b S/2}\le t^{Ab}.                 \tag{5}
~~~

For $0<t<H^2$ take $s=2A\ln(1/t)$. Using just the bound one on all log derivatives, the logarithm of the ratio in the contour comparison is

~~~math
            O(s^2 t^{1-2Aa_*}/H)=O(s^2 t^{1/4})=o(1)
~~~

uniformly since $`a_*\to0`$ and $1/H<t^{-1/2}$. Thus (5) also holds at these activities.

## Inserting sites in decreasing order

Write $D_b(t)$ for the Fourier coefficients of $e^{t\cos y}$. They are nonnegative, symmetric and sum to $e^t$. At each insertion translate the new site to zero by dividing the labels by the corresponding power of the unit. This preserves Haar measure, and the sites already included become a set $J$ of positive indices. By (5), for $0<t\le(1-3\delta/4)H$,

~~~math
 \frac{F_{\{0\}\cup J}(t)}{D_0(t)F_J(t)}
        =1+2\sum_{b\ge1}\frac{D_b(t)}{D_0(t)}Q_J(b;t)
        =1+O(t^{A+1}),
~~~

using $e^t-D_0(t)=O(t)$. This includes the empty $J$. Multiplication proves the first line of (3) on this slightly larger interval.

For $0<t\le(1-\delta)H$ put $u=(1+\delta/4)t\le(1-3\delta/4)H$. We have $D_1(u)\ge u/2$ and $D_0(u)\le e^u\le1+\delta/4$ eventually. Thus $e^{u\cos y}/D_0(u)$ dominates $1+t\cos y$ in every Fourier coefficient. Multiplication and integration preserve this comparison. The [one-site normalization](all-orders-decay-of-the-sparse-return-pressure.md#removing-the-diagonal-for-signed-returns) gives

~~~math
              1\le Z_I(t/2)\le F_I(u)/D_0(u)^m,
~~~

as desired. Since $\delta$ was arbitrary, this argument also gives the second line in any setting where the first line holds for every fixed $\delta$.

The proof allows an alternative choice of vector for the shift. If $\mathcal P(H)=o(H)$ is known separately, one may impose (2) on **any** $w$ in the range of $\Pi$ with $w_0=1$ and $`H\|w\|^2=O(1)`$. Indeed (4) only needs this norm bound, with the constant $C$ adjusted accordingly. The small-$`t`$ argument uses $\sup_{j\ge1}|w_j|\to0$, which follows from (2) as before.

## Transfer to a prime cycle

Let $p$ run through odd primes, $n=\lceil\log_2 p\rceil$, and let $\beta$ as above reduce to $x\in\mathbb F_p^\times$ by a ring homomorphism. Restrict $I$ to subsets of $[0,n)\cap\mathbb Z$. Write $F_I^p,Z_I^p$ for the analogues using phases $2\pi b x^j/p$ at a uniform $b\in\mathbb F_p$ and testing returns at $x$ modulo $p$. We prove (3) for these quantities under either of the following additional hypotheses.

1. Every relation at $x$ on $[0,n)$ with integer coefficients of magnitude at most $B$ vanishes at $\beta$, eventually for each fixed $B$.
2. There exist thresholds $s\to\infty$ such that, for each $I$, a minimizing lattice $L$ in the following display consists of relations vanishing at $\beta$. Write $\Lambda$ for the integer kernel of the reading on $I$ at $x$. Minimize

~~~math
             (m-\mathop{\mathrm{rank}} L)s+\ln\det L
                              \qquad (L\subseteq\Lambda)
~~~

using Euclidean covolume in the span.

For the first hypothesis it suffices that $d\ln n=o(n)$ with $d=\deg\beta$. Indeed any nonzero reading at $\beta$ has absolute norm at most $e^{nH}(Bn)^d<p$ eventually, whereas a modular relation forces divisibility by $p$. In particular the [selected near-minima](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction) meet this transfer hypothesis.

The second hypothesis holds for the [common lift from a single sparse count](a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) if $x$ has order at least $n$ and some nonempty mask in $[0,n)$ has log binary support per site $\rho\to0$. Take the greatest-rank minimizers, which nest in the one on $[0,n)$ after padding by zeros. That construction gives $s\gg\ln(1/\rho)/\rho$ and $H\le\rho+40s e^{-2s}\to0$. In both examples **the analytic hypothesis (2) still has to be checked on the chosen lifting unit**, or replaced by the variant above.

To prove the transfer, truncate the exponential at frequencies of magnitude $A$,

~~~math
              P_A(y)=\sum_{|b|\le A}D_b(t)e^{\mathrm i by}.
~~~

The omitted Fourier mass is $O_A(t^{A+1})$ by the exponential series since $\cos^j y$ has frequencies of magnitude at most $j$. Hence $P_A$ is uniformly positive for small $t$, and $e^{t\cos y}\le (1+O_A(t^{A+1}))P_A(y)$. The algebraic average of the product of the truncated factors is at most $F_I(t)$ by positivity of the Fourier coefficients. Under the first hypothesis the truncated product has the same average in both models, which gives the upper bound on $\ln F_I^p$. The lower bound follows from the product of the constant terms.

For the second hypothesis we extend the [transfer of the signed series](sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#transferring-the-signed-series) to bounded digits. Use independent integer digits $\xi_j$ with characteristic function $\phi(y)=P_A(y)/P_A(0)$. Write $p_b=\Pr(|\xi_j|=b)$ and $q=1-p_0=O(t)$, so eventually $0<q\le1/4$. Let $C=\Pr(\xi\in\Lambda)$ and $C_\beta=\Pr(\sum_{j\in I}\xi_j\beta^j=0)$. These probabilities are the two truncated averages divided by $P_A(0)^m$.

For real $y,u$,

~~~math
                |\phi(y-\mathrm i u)|
                    \le\phi(y)+q(\cosh(Au)-1).
~~~

Indeed decompose $\phi(y)=1-2q+\sum_{b=1}^A p_b(1+\cos(by))$ and use $|1+\cos(b(y-\mathrm i u))|=\cos(by)+\cosh(bu)$. In the Fourier average over the prime cycle, omitting a set of factors raises the average by a factor at most $p_0^{-1}$ per omission, by requiring the omitted digits to be zero in the original return. Thus expanding the product of these bounds gives, with $v'=\ln(1/q)$,

~~~math
 \mathbb E(e^{u\cdot\xi}\mid \xi\in\Lambda)
        \le\prod_{j\in I}\left[1+\frac q{1-q}(\cosh(Au_j)-1)\right]
        \le\exp(2A^2\|u\|^2/v').
~~~

The last step is the [scalar estimate for conditional moments](the-projection-bound-for-conditional-intersections.md#a-lattice-of-approximate-constraints) at $Au_j$.

Let $R$ project orthogonally off the span of $L$ and put $\Gamma=R\Lambda$. This is a lattice by rationality of the span. Each rank-$`r`$ sublattice of $\Gamma$ has determinant at least $e^{rs}$ by adjoining lifts of a basis to $L$ and using minimality. For $y\in\Gamma$ put $c_y=\Pr(\xi\in\Lambda,\ R\xi=y)$. Taking $u=v'y/(4A^2)$ gives

~~~math
                    c_y\le C\exp(-v'\|y\|^2/(8A^2)).
~~~

Also $c_y\le C_\beta$ since each fiber has one reading at $\beta$ and every atom of this reading is at most the zero atom by Fourier inversion with nonnegative factors $\phi$. Summing the geometric means of the two bounds and applying the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) to $e^{-s}\Gamma$ at squared width $8A^2 e^{-2s}/v'$ gives

~~~math
  0\le\ln(C/C_\beta)
     \le 2\ln\sum_{y\in\Gamma} e^{-v'\|y\|^2/(16A^2)}
     \le -2m\ln(1-q^{\,e^{2s}/(32\pi\mathrm e A^2)})\ll_A mt^A .
~~~

The exponent eventually exceeds $A$ since $s\to\infty$. This proves the first line of (3) on the prime cycle. The second follows by the same coefficient comparison as before.

## Gaussian deviations and random masks

In either model under the stated hypotheses, fix $0<\delta<1$. For $0<u\le(1-\delta)H/2$ with $mu^2\to\infty$,

~~~math
             \boxed{\displaystyle
             \ln\Pr(X_I\ge mu)=-(1+o(1))mu^2 .}                        \tag{6}
~~~

The same holds with $|X_I|$ in place of $X_I$. Here $X_I$ in the modular model uses the prime-cycle phases.

Indeed for $b$ in a fixed small neighborhood of $2$ depending only on $\delta$, (3) with $\delta/2$ and $A=3$ gives

~~~math
     \frac{\ln\mathbb E e^{bu X_I}}{mu^2}
                       = b^2/4+o(1),
~~~

since $\ln D_0(t)=t^2/4+O(t^4)$. Markov at $b=2$ proves the upper bound, also with arbitrary deterministic shifts of the phases since Fourier expansion bounds such a moment by the unshifted one. This includes a common shift by $\pi$ for the negative tail.

For the [lower bound by tilting](gaussian-deviations-on-arbitrary-masks-of-powers.md#recovering-a-sharp-count), take fixed small $\eta>0$ and tilt by $e^{bu X_I}$ at $b=2(1+\eta)$. Under the normalized tilt, Markov at the two neighboring parameters $b\pm2\eta$ bounds the probability outside $1\le X_I/(mu)\le1+2\eta$ by $2\exp((-\eta^2+o(1))mu^2)$. Removing the tilt on this interval gives a lower limit of at least $b^2/4-b(1+2\eta)$ for the log probability divided by $mu^2$. Let $\eta\downarrow0$.

Next take a uniform $k$-subset $J$ of $I$ for $1\le k\le (1-\delta)mH/2$. As in the [random mask comparison](sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#a-smaller-loss-on-random-masks), a specified support of size $l$ lies in $J$ with probability at most $(k/m)^l$. Every collision of distinct binary words gives a nonzero signed return. Thus for every fixed $A\ge3$,

~~~math
 \Pr(\text{two distinct binary words on }J\text{ have the same sum})
        \le \mathbb E Z_J(1)-1
        \le Z_I(k/m)-1
        \le \exp\big(C_{A,\delta}m(2k/m)^A\big)-1,                    \tag{7}
~~~

where on the prime cycle the series use modular returns. In particular for any fixed $0<\eta<1$ and $D>0$, if also $k\le m^{1-\eta}$ then this probability is $O_{\eta,D,\delta}(m^{-D})$ by choosing $A>(D+1)/\eta$. For the full interval at the selected near-minima, the size cutoff $k\le(1-\delta)nH/2$ holds automatically for $k\le n^{1-\eta}$ eventually, since $n=2^j$ and $H\gg(\ln j/j)^3$ there.

The estimate for $k$ near $mH/2$ controls the logarithm of the expected number of signed returns. It need not make the collision probability small at that scale. The hypotheses leave open both general control of the contracting coefficients and a uniform positive lower bound on $H$.
