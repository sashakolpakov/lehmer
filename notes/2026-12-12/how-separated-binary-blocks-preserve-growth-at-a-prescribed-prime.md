# How separated binary blocks preserve growth at a prescribed prime

Let $\alpha$ be an algebraic unit of degree $d$, with $H=\log M(\alpha)>0$. Let $A_m(z)$ be the set of ordinary binary sums on $1,z,\ldots,z^{m-1}$. Fix a block length $b\ge1$ and let $\rho_b$ be the probability that two independent fair binary words of length $b$ have equal values at $\alpha$. For each embedding $\sigma$ of $\mathbb Q(\alpha)$ put $r_\sigma=|\sigma\alpha|$ and define

```math
 V_\sigma=\sum_{i=0}^{b-1}\min(r_\sigma,r_\sigma^{-1})^{2i},
 \qquad L_b=\prod_\sigma \sqrt{V_\sigma},
 \qquad D_b=\frac{9}{16\rho_b}.
```

Each complex conjugate is counted separately, so $1\le L_b\le b^{d/2}$. For $k=2^q$, $q\ge0$, the construction below places $k$ copies of the same block alphabet at prescribed positions in a binary word of width $w$. Its $k$-tuples give distinct values at $\alpha$, and

```math
 |A_w(\alpha)|\ge D_b^k,\qquad
 w\le k\left(b+\frac{d\log(4\sqrt2)+\log L_b}{H}\right).               \tag{1}
```

Now fix **any** prime $p$ and root $x\in\mathbb F_p$ of the minimal polynomial of $\alpha$. Write $U=e^{(w-1)H} L_b$. For every $t>1$,

```math
 |A_w(x)|\ge
 \frac{(1-t^{-2})D_b^k}
      {\big[1+2t\sqrt{k}\,(U/p)^{1/d}\big]^d}.                        \tag{2}
```

If $(2t\sqrt{k})^d U<p$, at least $(1-t^{-2})D_b^k$ of the constructed tuples have pairwise distinct values at $x$. If $(2k)^d U<p$, the entire constructed alphabet product embeds at $x$. Formula (2) also applies when these injectivity bounds exceed $p$. The proof uses only the given root and takes no average over primes or multipliers.

## A common alphabet with controlled size at every embedding

For a binary word $W(Z)=\sum_{i<b}\epsilon_i Z^i$ let $c_b=\frac12\sum_{i<b}\alpha^i$. At an interval of width $m\ge b$ normalize the coordinate of $y\in\mathbb Q(\alpha)$ by

```math
    T_m(y)_\sigma=\frac{\sigma y}{\max(1,r_\sigma)^{m-1}\sqrt{V_\sigma}} .
```

Use the Euclidean norm $`\|v\|^2=\sum_\sigma |v_\sigma|^2`$ on the real $d$-dimensional space of conjugate-symmetric vectors. For fair independent bits, $`\mathbb E\|T_b(W(\alpha)-c_b)\|^2=d/4`$, since the centered bits have variance $1/4$ and are independent. Thus the words satisfying $`\|T_b(W(\alpha)-c_b)\|\le\sqrt d`$ have mass at least $3/4$. This property depends only on the endpoint. If $\mathcal B$ is their set of endpoints, Cauchy–Schwarz applied to their endpoint probabilities gives $|\mathcal B|\ge(3/4)^2/\rho_b=D_b$. Choose one ordinary binary representative for each member.

When a block starts at $a$ in a width-$`m`$ interval and $0\le a\le m-b$, the passage from $T_b(y)$ to $T_m(\alpha^a y)$ multiplies coordinate $\sigma$ by a scalar of magnitude at most one. Indeed that magnitude is $r_\sigma^a/\max(1,r_\sigma)^{m-b}$. If $J$ such blocks occupy fixed disjoint positions, the difference $D$ of any two of their combined values satisfies

```math
                         \|T_m(D)\|\le2J\sqrt d.                        \tag{3}
```

The sum of the shifted copies of $c_b$ is common to all assignments. This centering allows each individual contribution to use the fair-word square-root bound.

## Gaps at successive doublings

Start with $w_0=b$. For $0\le l<q$ let $J=2^l$. Put a copy of the existing width-$`w_l`$ pattern at position zero, leave $g_l$ zero digits, then put another copy at position $w_l+g_l$. Use

```math
  g_l=\left\lfloor\frac{d\log(2\sqrt2\,J)+\log L_b}{H}\right\rfloor,
  \qquad w_{l+1}=2w_l+g_l,\qquad w=w_q.                               \tag{4}
```

At a collision of two assignments, let $D_L,D_R$ be the differences of values within the left and right pattern, each evaluated at its own origin. Then
$D_L=-\alpha^{w_l+g_l}D_R$. At expanding embeddings, (3) bounds the coordinates $(\sigma D_R)r_\sigma^{g_l+1}/\sqrt{V_\sigma}$ using the normalized left difference. At contracting and neutral embeddings, (3) bounds $\sigma D_R/\sqrt{V_\sigma}$ from the right difference. The assembled vector has squared norm at most $2(2J\sqrt d)^2$. AM–GM on the squared coordinate magnitudes gives

```math
            |N(D_R)|\le e^{-(g_l+1)H}(2\sqrt2\,J)^d L_b<1 .
```

The extra one in $g_l+1$ comes from the last allowed exponent $w_l-1$ on the left. It makes the bound strict with the floor in (4). An algebraic integer of absolute norm less than one is zero. Hence both differences vanish, and induction from the distinct members of $\mathcal B$ proves injectivity over the field of $\alpha$. For the width, divide each doubling by $2^{l+1}$. The contribution per final block from all gaps is $\sum_{l<q}g_l/2^{l+1}$. Extending the nonnegative sum to infinity and using $\sum_{l\ge0}2^{-l-1}=\sum_{l\ge0}l2^{-l-1}=1$ gives (1).

## How many tuples can a single residue merge?

Sample $k$ independent uniform elements of $\mathcal B$, one at each designated position, and call their combined value $Y$. Although this law on an individual block can differ from its fair-word law, its normalized variance is at most $d$. Indeed its squared distance to $T_b(c_b)$ is bounded by $d$ everywhere, and centering at its actual mean minimizes squared distance. The diagonal contractions above and independence therefore give

```math
       \mathbb E\|T_w(Y-\mathbb E Y)\|^2\le kd.
```

Here the mean is taken in the real embedding space. A fraction at least $1-t^{-2}$ of all tuples lies in the radius-$`t\sqrt{kd}`$ ball about that common mean after normalization. Native injectivity makes these distinct points. For a nonzero native difference $z$ vanishing at $x$, the integer $N(z)$ is divisible by $p$. Indeed multiplication by $z$ on the power order $\mathbb Z[\alpha]$ has image in the kernel of its reduction to $\mathbb F_p$, which has index $p$. The determinant of that multiplication is $N(z)$. This argument also covers ramification and primes dividing the index of the power order.

Every such difference therefore satisfies

```math
   \|T_w(z)\|\ge \sqrt d\left(\prod_\sigma |T_w(z)_\sigma|\right)^{1/d}
              =\sqrt d\,(|N(z)|/U)^{1/d}
              \ge \sqrt d\,(p/U)^{1/d}.
```

Inside a single residue class, open balls of half this separation about the retained points are disjoint. Comparing their total volume to the ball with radius $t\sqrt{kd}$ plus that half-separation bounds the size of every fiber by the denominator in (2). If the diameter is strictly smaller than the separation, each fiber has size one. For the unfiltered product every tuple is within $k\sqrt d$ of the normalized sum of the shifted copies of $c_b$. This gives the whole-product injectivity threshold as well.

## An alternative when few conjugates are on the unit circle

Let $d_0$ be the number of neutral embeddings, and set

```math
            C_{\rm off}=\prod_{r_\sigma\ne1}
                     (1-e^{-|\log r_\sigma|})^{-1}.
```

One may construct a different common alphabet by keeping only the neutral-coordinate test $\sum_{r_\sigma=1}|\sigma(W(\alpha)-c_b)|^2\le d_0 b$. It also has mass at least $3/4$, since the expectation is $d_0b/4$. For $d_0=0$ keep every word. The lower bound $|\mathcal B|\ge D_b$ still holds. Use the same arrangement with

```math
 g_l=\left\lfloor\frac{\log C_{\rm off}+d_0\log(2\cdot2^l\sqrt b)}{H}
              \right\rfloor,\qquad
 w\le k\left(b+\frac{\log C_{\rm off}+d_0\log(4\sqrt b)}{H}\right).    \tag{5}
```

For any signed binary difference of width $m$, its magnitude at an off-circle embedding divided by $\max(1,r_\sigma)^{m-1}$ is at most $(1-e^{-|\log r_\sigma|})^{-1}$ by the geometric series. At a collision assemble the expanding bounds from the left and the contracting ones from the right, with the same $e^{-(g_l+1)H}$ gain. At the neutral embeddings the right difference has Euclidean norm at most $2J\sqrt{d_0b}$, since the shifts act there by isometries. Its neutral coordinate product is at most $(2J\sqrt b)^{d_0}$ by AM–GM, with the empty product equal to one. This proves the strict norm test and (5).

For the alphabet and width in (5), all $|\mathcal B|^k$ endpoints remain distinct at $x$ if $e^{(w-1)H}C_{\rm off}(2k\sqrt b)^{d_0}<p$. For $t>1$ at least $(1-t^{-2})|\mathcal B|^k$ remain pairwise distinct if

```math
             e^{(w-1)H} C_{\rm off}(2t\sqrt{kb})^{d_0}\lt p .
```

Indeed the variance of the neutral vector of the combined uniform tuple is at most $k d_0 b$. Retaining the radius-$`t\sqrt{k d_0 b}`$ ball about its mean yields the stated bound on the product for every difference. Formula (1) keeps its explicit degree bound even if an off-circle modulus tends to one.

## Transfer at a growing block length

For a sequence of sources, block widths and prescribed reducing primes, suppose $d\log(2b)=o(bH)$ and $k bH\le(1-\epsilon)\log p$ for some fixed $\epsilon>0$. Formula (1) gives $w=(1+o(1))kb$. Also $\log L_b\le(d/2)\log b$ and $d\log(4\sqrt k)=o(k bH)$, since $\log(k)/k$ is bounded. Thus $(4\sqrt k)^d U<p$ eventually. With $E_b=-\log\rho_b$ the $t=2$ injectivity statement gives

```math
            \log |A_w(x)|\ge k\big(E_b-\log(16/9)\big)+\log(3/4).
```

If $E_b\to\infty$, the logarithmic growth per position in the full word, including gaps, is at least $(1-o(1))E_b/b$. This transfers a measured collision entropy to a prescribed prime. Obtaining a positive absolute lower bound for the input rate in the slow regime remains open. An earlier independent-alphabet construction uses successive blocks of increasing lengths and removes possible colliding endpoint differences within each block. [Independent alphabets in consecutive binary blocks](../../solved-conjectures/research/lehmer-mahler-measure/independent-alphabets-in-consecutive-binary-blocks.md)
