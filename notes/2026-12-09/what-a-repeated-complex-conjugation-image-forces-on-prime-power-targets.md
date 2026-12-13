# What a repeated complex conjugation image forces on prime power targets

Let $b$ be a nontorsion algebraic unit, $E$ a finite Galois extension of $\mathbb Q$ containing $b$, $G$ its Galois group, and $c$ complex conjugation in one chosen embedding. For a conjugate $v\ne b^{-1}$ of $b$ put

```math
 q_v=\Pr_{g\in G}[g(v)=\overline{g(b)}].
```

When $q_v>0$, the absolute logarithmic Weil height obeys

```math
 h(b)\ \ge\ \tfrac12 q_v\,\mathop{\mathrm{arsinh}}(2^{-1/q_v}).
```

This quantity uses the frequency of the particular image $g^{-1}cg(b)=v$. Several members of the conjugacy class of $c$ can give the same image. Garza's Theorem 2 gives a height bound in terms of the cardinality of the whole conjugacy class, with separate real and nonreal constants. Garza, Ishak and Pinner's Theorem 2 with one summand gives the class-size bound below with the same constant in both signatures. Keeping the frequency of each individual image permits simultaneous estimates. [Garza, *On the height of algebraic numbers with real conjugates*](https://www.impan.pl/shop/en/publication/transaction/download/product/83776) · [Garza, Ishak and Pinner, Theorem 2](https://www.impan.pl/shop/en/publication/transaction/download/product/83338#page=3)

Indeed $bv-1$ is a nonzero algebraic integer, and $bv$ is a unit. The norm gives a nonnegative mean of $\ln(|g(bv)-1|/\sqrt{|g(bv)|})$. Write $u_g=|\ln|g(b)||$ and $w_g=|\ln|g(v)||$. Both have mean $2h(b)$ by the unit norm. Outside the matching event the summand is at most $(u_g+w_g)/2+\ln2$. On the event it equals $u_g+\ln(1-e^{-2u_g})$, with $w_g=u_g$. There $u_g>0$, as otherwise $g(bv)=1$. The function $\ln(1-e^{-2x})$ is increasing and concave for $x>0$, and the conditional mean of $u_g$ is at most $2h(b)/q_v$. Jensen's inequality now gives

```math
 0\le 2h(b)+(1-q_v)\ln2+q_v\ln(1-e^{-4h(b)/q_v}).
```

Rearranging using $e^x-e^{-x}=2\sinh x$ proves the bound.

Let $L$ be the number of elements in the conjugacy class of $c$ in $G$. Some image different from $b^{-1}$ has positive probability. Otherwise every conjugate of $b$ would have modulus one, which is impossible for a nontorsion unit. For that image $q_v\ge1/L$, since $g^{-1}cg$ is uniform on the class. Thus

```math
 h(b)\ge \frac{1}{2L}\mathop{\mathrm{arsinh}}(2^{-L}).
```

In particular, a unit of degree $r$ with bounded positive log Mahler measure and without unit-circle conjugates must have at least $(1-o(1))\log_2 r$ different images under the conjugates of $c$ as $r\to\infty$. Indeed no image is $b^{-1}$ in this case, and their probabilities sum to one. From the first bound $r q_v 2^{-1/q_v}=O(1)$ uniformly, since $`\mathop{\mathrm{arsinh}}x\ge x/2`$ for $0\le x\le1$. This forces $\max_v q_v\le (1+o(1))/\log_2 r$.

## Simultaneous bounds for the images different from the inverse

Let $V$ be the set of all images $v\ne b^{-1}$ having $q_v>0$. Put $t=|V|$ and $\rho=\sum_{v\in V}q_v$. Thus $\rho$ is the proportion of conjugates of $b$ off the unit circle, $t\ge1$, and $\rho\ge t/L$. With absolute implied constants,
```math
 h(b)\ \gg\ \frac{(\rho\ln(2t)/t)^2}{\ln(2t/\rho)} .
```
In particular $h(b)\gg1/(L^2\ln(2L))$ always. If $\rho$ is bounded below, then $h(b)\gg_\rho \ln(2L)/L^2$. The individual positive-real conjugate estimate applied to $bv$ gives $h(b)\gg q_v^2/\ln(2/q_v)$ for every $v\in V$.

Here is the simultaneous argument. Put $a_v=\mathbb E_g[{\boldsymbol1}_{g v=\overline{g b}}|\ln|g b||]$. The events for distinct $v$ are disjoint, and discarded circle conjugates contribute zero radial logarithm. Hence $\sum_v a_v=2h(b)$. Each $x=bv$ is a nontorsion unit. Indeed it is different from one and has a positive real conjugate. Fix an integer $J\ge2$, put $T=J(J-1)/2$, and use the auxiliary polynomial
```math
 A_J(Z)=\prod_{j=1}^{J-1}(1-Z^j)^{J-j}.
```
For a conjugate $x'=g(x)$ choose $z=x'$ or $z=1/x'$ so $|z|\le1$. The product of the norms of $1-x^j$ is nonzero. Reflection and $\sum_{j<J}j(J-j)/T=(J+1)/3$ give $\mathbb E_g[T^{-1}\ln|A_J(z)|]\ge-(J+1)h(x)/3$. On the disk the Vandermonde determinant at $1,z,\ldots,z^{J-1}$ and Hadamard's inequality give $T^{-1}\ln|A_J(z)|\le\ln J/(J-1)$. At a matching embedding, $z=e^{-2|\ln|gb||}$, and each factor $1-z^j$ is at most $2J|\ln|gb||$. Jensen's inequality conditional on the match therefore gives
```math
 0\le (J+1)h(x)/3+(1-q_v)\ln J/(J-1)+q_v\ln(2J a_v/q_v).
```
This is the positive-real conjugate argument with the actual sum of radial logarithms on each matching set retained. [Earlier Vandermonde estimate (CO3)](../../solved-conjectures/research/lehmer-mahler-measure/conjugate-pair-orbits-in-the-quartic-trace-criterion.md#positive-real-conjugates-of-a-small-height-unit)

Sum over $v$, using $h(x)\le2h(b)$ and Jensen with weights $q_v/\rho$. For small $h=h(b)>0$ choose $J=\lceil\sqrt{\ln(1/h)/h}\rceil$ and $z_0=\sqrt{h\ln(1/h)}$. Then for an absolute $C$,
```math
 \rho\ln(\rho/(Cz_0))\le Ct z_0 .
```
With $w=t z_0/\rho$ this implies $Cw e^{Cw}\ge t$ after enlarging $C$. Hence $z_0\gg \rho\ln(2t)/t$. Inverting the increasing function $h\ln(1/h)$ near zero gives the displayed lower bound; one may use $\ln(2t/\rho)$ in the denominator as it dominates $\ln(2t/(\rho\ln(2t)))$ up to an absolute factor. Applying the same argument to the single fiber $v$ with $a_v\le2h$ gives the individual estimate. The remaining bounded-height range is absorbed in the constants.

For a sequence of degree-$`d`$ units with $H=d h(b)\to0$ and a fixed positive lower bound on the off-circle fraction, the number $t$ of distinct conjugation images other than the inverse satisfies $t/\sqrt{d\ln d}\to\infty$. Indeed $H\gg d\ln(2t)/t^2$, first giving $t\gg\sqrt d$ and then the assertion on substituting this estimate into the logarithm.

## Prime reductions of radical equations in varying fields

Fix a nontorsion target $\gamma$ of degree $r$, and measure $L$ in the normal closure of $\mathbb Q(\gamma)$. For an algebraic unit $\alpha$ with $\alpha^s=\gamma$, take $e=[\mathbb Q(\alpha):\mathbb Q(\gamma)]$ and $b=N_{\mathbb Q(\alpha)/\mathbb Q(\gamma)}\alpha$. Each conjugate in this norm differs from $\alpha$ by an $`s`$th root of unity, so $h(b)=e h(\alpha)>0$. The unit $b$ belongs to $\mathbb Q(\gamma)$ and the preceding inequality gives

```math
 H=\ln M(\alpha)=r h(b)
      \ \ge\ \frac{r}{2L}\mathop{\mathrm{arsinh}}(2^{-L}).
```

Consider prescribed families of equations $P(y^s)=0$ with the subpower total size in the [prime transfer inequality](subset-sums-when-a-power-has-a-totally-real-or-cm-lift.md). The fields of the targets can have mixed signature. If $r/(L2^L)\to\infty$ along a sequence of marked targets then $K_n(y)=p^{1-o(1)}$ on the same retained primes. Indeed nonunit factors have all native words distinct. For a unit factor the [native maximum-atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) gives at least $\exp(n I(H))$ native endpoints, where $I(H)\to\ln2$ as $H\to\infty$. The prime transfer inequality loses $o(\ln p)$ in their log count. If $`r\mathop{\mathrm{arsinh}}(2^{-L})>L\ln n`$, then every native word at that width is already distinct, because any signed difference $F$ has $`M(F)\le\|F\|_2\le\sqrt n`$ by Jensen and Parseval.

The simultaneous bound strengthens the near-full criterion to $L^2\ln(2L)=o(r)$ over arbitrary signatures. If the proportion of off-circle conjugates of $\gamma$ is bounded below, $L^2=o(r\ln(2L))$ suffices. Indeed $b^s=\gamma^e$, so $\rho$ for the relative norm equals the off-circle proportion of the target. These criteria allow normal closures in which complex conjugation is far from central. They give no bound for the conjugation classes associated to every high-order prime multiplier.
