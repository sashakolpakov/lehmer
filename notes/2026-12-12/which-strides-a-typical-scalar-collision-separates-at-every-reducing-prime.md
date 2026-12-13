# Which strides a typical scalar collision separates at every reducing prime

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ and log Mahler measure $0<H\le(\ln2)/2$. Assume every positive power generates $\mathbb Q(\alpha)$. Take **any** root $x$ of its minimal polynomial modulo $p$, and put $n=\lceil\log_2p\rceil$. Let $G=U-V$ for two independent fair binary words of width $n$, conditional on $G(x)=0$. Write $J_q=\gcd(G(xZ),Z^q-1)$, taken monic over $\mathbb F_p$. The cyclic shifts of the residue-class contribution vector span a space of dimension $q-\deg J_q$. This concerns formal shifts of the vector of $q$ contributions. The random word itself may use both ends of the width.

At every sufficiently large reducing prime, with $K=\lfloor(\ln2)/H\rfloor$ and $\delta=3/(4\ln2)-1>0.08$,

```math
 \Pr\big[G'(x)=0\ \text{or}\ J_q\ne Z-1\ \text{for some }2\le q\le K
               \mid G(x)=0\big]
 \le 4(9n)^d(1+K)^2 e^{-\delta nH}.                                  \tag{1}
```

In particular the one-edge probability $R_n(x)=\Pr[G(x)=0,\ G(-x)\ne0]$ differs from the ordinary collision probability $Q_n(x)$ by a relative fraction at most $(9n)^d e^{-n[I(2H)-H]}$, with $I$ defined below. For every fixed $A>0$ there also exists $c_{\alpha,A}>0$ such that the conditional failure probability in (1) is at most $n^{-A}$ with $K$ replaced by $\lfloor c_{\alpha,A}n\rfloor$. Both results hold for **every** root at every sufficiently large reducing prime. They apply to equal-size subsets as well, with an extra factor $n+1$ in (1) and an adjusted constant $c_{\alpha,A}$ in the linear range. The latter range uses the [fixed sparse word separating all torsion twists](one-sparse-binary-collision-that-separates-every-root-of-unity-twist.md).

## The estimate uniform in the measure

For a monic unit polynomial of log measure $t$, the collision probability modulo that polynomial at width $m$ is at most $e^{-mI(t)}$, where $`I(t)=v\mathop{\mathrm{arctanh}}v-t`$ and $v=\sqrt{1-e^{-2t}}$. This includes repeated factors. The native support bound at $\alpha$ gives $Q_n(x)\ge (9n)^{-d}e^{-nH}$. [Native atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Support count](one-sparse-binary-collision-that-separates-every-root-of-unity-twist.md#a-pair-of-words-at-measures-bounded-away-from-one)

For every stride $q\le n$, the $q$ residue classes of exponents are independent before conditioning. In class $a$ the difference is $x^a$ times an ordinary difference of length $m_a$ at $x^q$. The corresponding native unit $\alpha^q$ has degree $d$ and log measure $qH$. Every nonzero native difference has absolute norm at most $n^d e^{(m_a-1)qH}\le n^d e^{(n-1)H}<p$ once $p$ is large enough. Thus the equality partitions of each lane transfer exactly, simultaneously at all strides. Every atom of the lane difference has mass at most its zero atom by Cauchy–Schwarz, and the latter is at most $e^{-m_a I(qH)}$.

For a monic divisor $F$ of $Z^q-1$ of degree $t$, reduction modulo $F$ gives $t$ independent conditions on those $q$ lane differences. The first $t$ columns are the basis $1,Z,\ldots,Z^{t-1}$. Fixing the other lanes determines these $t$ uniquely. The *unconditional* probability of $F\mid G(xZ)$ is therefore at most $e^{-t\lfloor n/q\rfloor I(qH)}$. For the failure at a particular $q$ under scalar equality take $F=(Z-1)f$ for some other irreducible factor $f$ of $Z^q-1$. There are at most $q-1$ choices, all of degree at least two after multiplication by $Z-1$. Here $q<p$, so $Z^q-1$ is squarefree, including when it does not split. For $q=2$ both lane differences must vanish and their lengths sum to $n$, giving the sharper one-edge estimate in the statement.

Differentiation gives $`I'(t)=(1-v^2)\mathop{\mathrm{arctanh}}(v)/v\ge e^{-2t}`$. Consequently for $0<t\le\ln2$,

```math
                2I(t)/t\ge (1-e^{-2t})/t\ge 3/(4\ln2)=1+\delta.
```

The last ratio on the left decreases in $t$. Thus $2\lfloor n/q\rfloor I(qH)\ge (1+\delta)nH-2\ln2$, using $I(t)\le\ln2$. A simultaneous derivative failure at $x$ lifts to a double zero at $\alpha$, since the norms of a nonzero $G(\alpha)$ and $G'(\alpha)$ are at most $n^{2d}e^{nH}<p$. Its unconditional probability is at most $e^{-nI(2H)}$ by applying the native bound to the squared minimal polynomial. Divide the sum of these bounds by $Q_n(x)$ to get (1). Also, given a common scalar endpoint, the two words have independent identically distributed cardinalities on $`\{0,\dots,n\}`$. Cauchy–Schwarz gives probability at least $1/(n+1)$ that those cardinalities match, proving the equal-size variant.

## A logarithmic gain from pairing the lanes

For any $0<\epsilon\le\delta$, the same exponential rate $e^{-\epsilon nH}$, with prefactor $O(K^3)(9n)^d$, holds if every $2\le q\le K$ satisfies at least one of

```math
              qH\le\ln2,\qquad (1+\epsilon)qH\le\ln\lfloor q/2\rfloor-1.       \tag{3}
```

For every fixed $0<\eta<1$, this includes all $q\le(1-\eta)\ln(1/H)/H$ for sufficiently small $H$, with $\epsilon=\min(\delta,\eta/2)$. Indeed when $qH>\ln2$ one has $\ln\lfloor q/2\rfloor\ge\ln(1/H)-O(1)$, and $(1+\epsilon)(1-\eta)<1$.

Fix a nonidentity $`q`$th root $\zeta\in\overline{\mathbb F}_p$. Take $m=\lfloor n/q\rfloor$ positions per lane and pair adjacent lanes into $r=\lfloor q/2\rfloor$ pairs. In each pair the map from its two scalar subtotals to its readings at $x,x\zeta$ has rank two over $\mathbb F_p$, since the consecutive coefficients $\zeta^a,\zeta^{a+1}$ differ. A uniform joint character therefore restricts to two independent uniform scalar characters on each pair. Fourier inversion for the joint difference has nonnegative factors. Drop the omitted sites and apply Hölder across the $r$ pairs, with all exponents $r$. The joint return probability is at most the square of the scalar return probability for the sum of $r$ independent width-$`m`$ word differences at $x^q$. All such returns lift to $\alpha^q$ since their coefficients have magnitude at most $r$ and $(rm)^d e^{q(m-1)H}<p$.

Write $D_s=\sum_{j\in\mathbb Z}e^{-j^2/(2s^2)}$, $s^2=r/2$ and $t=qH$. The native stacked return costs at least $mJ$, with $J=\ln(D_s/D_{s e^{-t}})$. Indeed its Fourier factors are $\cos^{2r}(\pi z)$, bounded by the characteristic function of the discrete Gaussian of parameter $s$. The reflected Gaussian bound for the native relation lattice gives unnormalized mass at most $D_{s e^{-t}}^{m-\min(m,d)}$ and the normalization is $D_s^m$. [Fourier comparison and reflected Gaussian bound](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

It suffices to treat $t>\ln2$ under the second condition in (3). If $t\le\tfrac12\ln r$, Poisson summation gives $J\ge t-\ln(1+2\sum_{j\ge1}e^{-\pi^2j^2})>t-0.00011$. Otherwise $D_s\ge\sqrt{\pi r}$ and comparison with an integral gives $`D_{s e^{-t}}\le1+\sqrt{\pi r}\,e^{-t}\le1+\sqrt\pi`$. In both cases $2J\ge(1+\epsilon)t$, since $\ln\pi-2\ln(1+\sqrt\pi)>-1$. Also $e^{2J}\le(1+\sqrt{\pi r})^2=O(q)$. Thus $e^{-2mJ}\ll q e^{-(1+\epsilon)nH}$. Sum over fewer than $q$ nontrivial twists for each $q$, then divide by $Q_n(x)$. This proves (3) with the stated prefactor, including the derivative estimate from (1).

## Linear range at each reducing prime

Fix a signed word $B$ of weight $w$ and span $b$ from the sparse twist theorem, removing an initial monomial. There is $c_B>0$ for which $B(x\zeta)\ne0$ at **every** reducing prime sufficiently large and every nontrivial root of unity $\zeta\in\overline{\mathbb F}_p$ of order $q\le c_B n$. Indeed extend the chosen reduction to a splitting field of $B$ containing $\alpha$. Every other root $\beta$ gives a nontorsion unit $u=\beta/\alpha$, and $0<|N(u^q-1)|\le e^{C_B(q+1)}$ in that fixed field, uniformly over this finite list. Choose $c_B$ so the upper bound is below $p$. Such a ratio cannot reduce to $\zeta$. The root $\alpha$ itself reduces to $x$.

Write $E_N(y)$ for the negative log collision probability at $y$ on $N=n-b+1$ ordinary sites. The disjoint-block Fourier estimate for a witness separating primary and secondary marks gives

```math
  \Pr[G(y)=0\mid G(x)=0]\le e^{-c_w E_N(y)},\qquad
  c_w=\frac{4^{1-w}}{(2-4^{1-w})(w(w-1)+1)},                           \tag{2}
```

whenever $B(x)=0$ and $B(y)\ne0$. It applies to secondary marks in finite extension fields as well. [Independent-block comparison, equation (1)](how-one-signed-relation-changes-the-joint-collision-rate.md)

For every fixed $u>0$, all sufficiently large $p$, and $N\ge n/2$, one has $E_N(y)\ge u\ln n$ for every $y\in\overline{\mathbb F}_p^\times$ of order greater than $2D^2$, with $D=\lceil8u+8\rceil$. Here is a prefix proof. Take $m=\lfloor\ln p/(4\ln\ln p)\rfloor$. If its binary sums are all distinct, $E_N(y)\ge m\ln2$. Otherwise choose a signed collision, discard its initial monomial and take a monic irreducible unit factor $P$ marked at $y$. Its degree $d'<m$ and $M(P)\le\sqrt m$ by Jensen and Parseval. Every other signed collision $V$ of width $m$ satisfies $P\mid V$ because its resultant, if nonzero, would be divisible by $p$ but at most $m^{d'}M(P)^{m-1}\le m^{3m/2}<p$. Hence the entire prefix partition agrees with its native partition at $P$.

If $d'\le D$, a cyclotomic $P=\Phi_j$ would force $`\mathop{\mathrm{ord}}(y)\mid j\le2(d')^2`$. The inequality follows from $\varphi(j)\ge\sqrt{j/2}$. Nontorsion units of these bounded degrees have a positive log-measure gap depending on $D$, by Kronecker and finiteness of the bounded-measure coefficient lists. The native bound then gives $E_N(y)\gg_D m$. If $d'\ge\sqrt m$, the first $d'$ bits have distinct native sums. Otherwise for $D<d'<\sqrt m$ set $k=\lfloor m/d'\rfloor$. Each of the $k$ complete consecutive power bases gives independent uniform circle coordinates under the Haar character of the native order. In Fourier inversion, Hölder on these blocks bounds the native collision probability by $[\binom{2k}k4^{-k}]^{d'}\le(k+1)^{-d'/2}$. In fact the scalar integral is $`\int_0^1\cos^{2k}(\pi t)\,dt`$, and the bound follows from its product $\prod_{j=1}^k(1-1/(2j))$. This gives $E_N(y)\ge(D/4)\ln m\ge u\ln n$ for large $p$. [Power-basis argument](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

Finally $`p\le |N(\alpha^{\mathop{\mathrm{ord}}(x)}-1)|\le2^d e^{H\mathop{\mathrm{ord}}(x)}`$. For $y=x\zeta$ with $\zeta$ of order $q$, one has $`q\mathop{\mathrm{ord}}(y)\ge\mathop{\mathrm{ord}}(x)`$. Choose $u>(A+4)/c_w$, then $c_{\alpha,A}\le\min(1,c_B)$ small enough that $q\le c_{\alpha,A}n$ gives $`\mathop{\mathrm{ord}}(y)>2D^2`$. Each nontrivial twist then costs at least $c_wu\ln n$ in (2), and there are fewer than $n^2$ such twists across all tested strides. The derivative failure from (1) is exponentially small for the fixed source. This proves the linear-range bound, including after the extra $n+1$ conditioning loss for balanced words.
