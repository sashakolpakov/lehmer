# What dispersing the same number of random hits does to a binary sum

Consider a Salem number $\lambda=e^H$, $L=\ln(1/H)$ and the ordinary powers at sites $0,\ldots,n-1$. Assume $H\to0$, $L=o(nH)$ and $d\ln(2n)=o(nH)$, where $d=\deg\lambda$. Use $n=mr$ sites in $m$ consecutive rows of $r$ sites, with $rH\sim L/2$. In particular the common weight is $m\sim2nH/L$. Compare three ways to sample a word of this weight.

* Choose one position uniformly and independently in every row. The negative logarithm of its **largest endpoint probability** is $(1+o(1))nH$.
* Choose a uniform $m$-subset of all $n$ positions. Every fixed Rényi entropy of order $a>1$ is $o(nH)$. If also $d\ln(2n)=o(m\ln L)$, it is $(a/(a-1)+o(1))m\ln L$, with coefficient one at infinity. Every fixed order below one still gives $(1+o(1))nH$, and the Shannon entropy is at least $(1-e^{-2}-o(1))nH$.
* Uniformly permute the sites before forming the rows, then fix the partition and choose one uniform hit independently in each row. With probability tending to one over the partition, every fixed higher-order entropy has the same leading value as on the uniform full layer under the stronger degree hypothesis.

These assertions transfer to the actual prime cycle at $n=\lceil\log_2 p\rceil$ and any scalar reduction of the chosen unit. For a width that is not a multiple of the desired row length, take $m$ to be the nearest integer to $2nH/L$ and divide all $n$ sites into rows of lengths $\lfloor n/m\rfloor$ and $\lceil n/m\rceil$. The proof uses the shorter length in the gap bound and the longer one for the bin range, changing $T$ there by at most $h$. The event and occupancy bounds below change by a factor at most $(1+1/\lfloor n/m\rfloor)^m$, which is $\exp(o(m))$. All three distributions are supported in the same ordinary cube. The earlier sparse dictionaries count distinct endpoints at a prescribed weight. Here the probabilities refer to uniform choices at every permitted site. [Dissociated exact-weight dictionaries](how-many-dissociated-masks-can-share-an-ordinary-binary-endpoint.md) · [Sparse exact-weight support in several embeddings](an-exact-sparse-weight-captures-every-fixed-portion-of-the-expanding-spectrum.md)

## Counting the candidates at each row

The row estimate only needs one expanding conjugate $z$, at any angle. Write $h=\ln|z|$, $L=\ln(1/h)$ and $T=rh$. Suppose $h\to0$, $T/L\to c\in(0,\infty)$ and $m\to\infty$. Let $Y$ be the endpoint of the one-hit-per-row law. We write $H_0$ for log support, $H_1$ for Shannon entropy, $H_\infty$ for negative log maximum probability, and $H_a=(1-a)^{-1}\ln\sum_y\Pr(Y=y)^a$ at other positive orders. The row length determines three entropy bounds for the algebraic endpoint.

```math
 \begin{aligned}
 H_\infty(Y)&\ge m\min(T,L/2)-O(m+T),
 \\ H_1(Y)&\ge mL\big(f(c)-o(1)\big),
 \\ H_a(Y)&\ge m\min(T,L)-O\!\left(\frac{m\ln(2+T)+T}{1-a}\right)
                         &&(0\le a<1),
 \\ f(c)&=
 \begin{cases}
 c & 0\lt c\le 1/2,
 \\ c-(2c-1)^3/(6c^2) & 1/2\le c\le1,
 \\ 1-1/(6c^2) & c\ge1 .
 \end{cases}
 \end{aligned}
```

In particular, at $T\sim L$ the Shannon bound is $(5/6-o(1))mL$ while every fixed order below one yields $(1-o(1))mL$. These bounds count exact equalities of finite words.

Divide the $r$ sites within a row into $\lceil T\rceil$ consecutive bins whose lengths differ by at most one. All lengths are between $1/(2h)$ and $2/h$ for large widths. If the chosen site in row $i$ is $J_i$ relative to its start, let $B_i$ be $h$ times its bin's first site. Thus $0\le B_i\le T$ and $|hJ_i-B_i|\le2$. Condition on the bins in all rows. The choices within them remain uniform and independent.

Read the rows from last to first at the embedding $z$. Given the total and the later choices, the possible $z^{J_i}$ belong to a disk of radius at most $C e^{B_{i-1}-T}$ for $i\ge1$. Indeed each earlier row $j$ contributes, after division by $z^{ir}$, a term of magnitude at most $e^{B_j+2-(i-j)T}$. All rows earlier than $i-1$ together have magnitude $O(e^{-T})$. Inside row $i$ the successive radii $|z|^j$ have gaps at least $h e^{B_i}$. Their intersections with any such disk therefore permit at most $1+C'e^{L-T+B_{i-1}-B_i}$ choices. The first row is unique once the later ones and the total are known. Consequently the conditional logarithm of the maximum endpoint probability is bounded above by

```math
        -mL+O(m)+\sum_{i=1}^{m-1}[L-T+B_{i-1}-B_i]_+ .                 \tag{1}
```

As a function of the bin coordinates in $[0,T]^m$, the sum in (1) is convex in each coordinate. Its maximum on the full box occurs at a vertex. At a vertex the two transition counts differ by at most one. A constant edge costs $[L-T]_+$ and a matched pair of transitions costs $L+[L-2T]_+$. The per-edge cost is thus at most $\max(L-T,L/2)$ on average, up to an $O(T+1)$ boundary term when $T/L$ stays in a compact subinterval of $(0,\infty)$. This proves the $H_\infty$ bound, which survives averaging the conditional probabilities.

For Shannon entropy, average the conditional bound before removing the conditioning. Couple each $B_i$ to $T U_i$ with $U_i$ uniform on $[0,1]$ and $|B_i-TU_i|\le3$ by taking $J_i=\lfloor r U_i\rfloor$. The $U_i$ are independent. After division by $mL$ the lower bound is $1-\mathbb E[1-c+c(U_0-U_1)]_++o(1)$. The difference of the two uniforms has density $1-|v|$ on $[-1,1]$. Integration gives the displayed $f$.

Finally consider the event that every hit lies in the first bin of its row. Its probability $w$ is at least $\exp[-O(m\ln(2+T))]$. Formula (1) on that event gives conditional min-entropy at least $m\min(T,L)-O(m+T)$. If its conditional law is $\nu$ and the original law is $\mu$, then $\mu(y)\ge w\nu(y)$. For $0<a<1$, summing the $`a`$th powers gives $H_a(\mu)\ge H_a(\nu)+a\ln(w)/(1-a)$. For $a=0$ the support inclusion suffices. These inequalities give the third bound.

## The largest atom when only the total weight is fixed

Take a positive real conjugate $\lambda=e^h>1$, and let $Z$ be the endpoint at a uniform $s$-subset of all $n$ sites. Write $H=\ln M(\lambda)$ and assume $0<H\le1$. For any value $y$, at most $(1-e^{-h})^{-s}$ such subsets give $y$. Indeed the fractions $\lambda^j/y$ sum to one on each representation. Summing these fractions over all representations and deleting their marked site bounds the fiber by the largest fiber for weight $s-1$ times

```math
                 \sum_{j\ge0:\,\lambda^j\le y}\lambda^j/y
                       \le (1-e^{-h})^{-1}.
```

Induction from weight zero proves the bound. Hence $H_\infty(Z)\ge s\ln(n(1-e^{-h})/s)$, using $\binom ns\ge(n/s)^s$. The same counting argument is a special case of the fractional matching bound for equal positive representations. [Positive representations at a common endpoint](../2026-12-09/how-many-disjoint-positive-representations-can-share-one-value.md)

For an upper bound valid at any signature suppose $H\to0$ and $s=o(nH)$. With $u=\lceil s/H\rceil$ the probability of choosing all $s$ positions in the first $u$ is at least $[(u-s+1)/n]^s$. The unrestricted binary words in this prefix take at most $\exp(uH+O(d\ln(2n)))$ different values. To see this, partition each real or complex conjugate coordinate into intervals or squares whose diameter is less than one. The absolute norm of any nonzero difference is at least one, so each product cell contains at most one endpoint. The coordinate magnitudes are at most $u\max(1,|\sigma\lambda|)^{u-1}$, giving the count with each complex pair counted twice in $d$. A set of mass $w$ on at most $N$ endpoints gives $H_a\le \ln N+a\ln(1/w)/(a-1)$ for $1<a<\infty$ by the power-mean inequality. For $a=\infty$ use the largest probability at least $w/N$. Consequently

```math
         H_a(Z)\le \frac{a}{a-1}s\ln(nH/s)+O_a(s+d\ln(2n)),
                     \qquad 1\lt a\le\infty,                              \tag{2}
```

with coefficient one at infinity. When $h=H$ and $d\ln(2n)=o(s\ln(nH/s))$, the matching peak bound gives $H_\infty(Z)=(1+o(1))s\ln(nH/s)$. Taking $s=m\sim2nH/L$ proves the second assertion.

For a Salem number the expanding embedding has $h=H$. The unrestricted full cube has log support at most $nH+O(d\ln(2n))$ by the same cell count. Combined with (1), this proves the first assertion, and every Rényi order agrees to the same precision. At a reducing prime, any nonzero difference between native binary endpoints has absolute norm at most $n^d e^{(n-1)H}$. If this is less than $p$, equality of ordinary words after reduction implies native equality. At the stated logarithmic width the condition holds eventually. Thus the comparison concerns actual finite-prime probabilities as well. The common exponent $H$ can still tend to zero in these conditional estimates.

## The Rényi entropies of the full layer

Return to $s=m$, $rH\sim L/2$ and $h=H$. The one-per-row event for a uniform $m$-subset has probability $r^m/\binom{mr}{m}\ge e^{-m}$. The conditional law is the independent full-row law. Applying the mixture inequality for orders below one gives $(1+o(1))nH$ at every such fixed order.

For $1<a\le\infty$ assume $d\ln(2n)=o(m\ln L)$. This also implies $L=o(m\ln L)$ since eventually $n>1/H$. Let $K=6a/(a-1)$, with $K=6$ at infinity, and set $g_0=\lceil Km\ln L/L\rceil$. The probability of occupying at most $g_0$ of the $m$ rows is at most

```math
       \binom{m}{g_0}\frac{\binom{g_0r}{m}}{\binom{mr}{m}}
       \le\binom{m}{g_0}(g_0/m)^m
       \le \exp[-(1-o(1))m\ln L].
```

Otherwise condition on the row counts. Retain every nonempty row with at most $r/2$ hits, thus retaining at least $g_0-2m/r=(1-o(1))g_0$ rows. In each retained row distinguish one of its hits uniformly and freeze the remaining positions. Freeze every hit in the other rows. The distinguished choices are conditionally independent, each uniform over at least $r/2$ possible sites. Their joint law is pointwise at most $2^g$ times the uniform row law on these $g$ retained rows. The first bound from (1) also holds on any $g$ rows, since the missing rows only reduce the earlier disk radius. The largest conditional endpoint probability is therefore at most $\exp[-(1/2-o(1))gL+O(L)]$. This upper bound holds after mixing over the conditioning subject to the occupied-row event.

Write the distribution as the sum of its two subprobability measures. The $\ell^a$ norm of the part with few occupied rows is at most its mass. For the other part, interpolation with its mass at most one bounds its $\ell^a$ norm by the $1-1/a$ power of the maximum atom. By the choice of $K$, the latter bound is $\exp[-(3-o(1))m\ln L]$. The triangle inequality gives $`\|\Pr(Z=\cdot)\|_a\le\exp[-(1-o(1))m\ln L]`$. Equation (2) supplies the matching upper entropy, since $\ln(nH/m)=\ln L+O(1)$. Thus it is the concentration of many hits into few rows that determines the higher-order exponent.

## One independent hit from each randomly formed row

For any partition into $m$ rows of size $r$, the uniform one-per-row probability of a prescribed mask is either zero or $r^{-m}$. It is at most $\binom nm/r^m\le e^m$ times the uniform layer probability. The endpoint laws satisfy the same pointwise domination. Thus every partition has $H_a\ge H_a(Z)-am/(a-1)$ at $1<a\le\infty$, with the usual limit at infinity.

For a uniform random partition, set $u=\lceil m/H\rceil$ and let $K_i$ count the sites in row $i$ that belong to the first $u$ positions. This hypergeometric count has mean $u/m$ and variance at most its mean. Chebyshev's inequality shows that the expected fraction of rows with $K_i<u/(2m)$ is $O(H)$. With probability $1-O(\sqrt H)$ this fraction is at most $\sqrt H$, by Markov's inequality. Fix any such partition. Freeze one prescribed hit in each exceptional row and require the other rows to choose a site in the prefix. The negative log probability of this event is at most

```math
                 m\ln(2n/u)+\sqrt H\,m\ln r
                    =(1+o(1))m\ln L.
```

Its endpoints are in a translate of the ordinary width-$`u`$ cube, of log size $O(m+d\ln(2n))$. The same mass inequality as in (2) gives the upper entropy $(a/(a-1)+o(1))m\ln L$ under the stronger degree hypothesis. The exceptional event for the partition is independent of $a$. This proves the comparison with the same number of independent choices in chronological rows.

## Shannon entropy from the spacings of the hits

The Shannon lower bound holds more generally for $s\sim b nH/L$ with any fixed $b>0$. Order the $s$ hit sites as $J_1<\cdots<J_s$. Divide $[0,n)$ into $\lceil nH\rceil$ consecutive bins of almost equal lengths, so their sizes are between $1/(2H)$ and $2/H$. Condition on the counts, retaining each bin with one or more hits and at most half its sites occupied. Distinguish one uniform hit in each retained bin, freezing the other hits as above. Let $B_1<\cdots<B_g$ be $H$ times the first sites of the retained bins. Their gaps are bounded below by an absolute positive constant. Thus when reading from the top the uncertain earlier sum has magnitude $O(e^{B_{i-1}})$ by a geometric series. Radial spacing is at least $H e^{B_i}$. Each retained bin has at least a constant times $1/H$ equiprobable choices for its distinguished hit. The same candidate count as in (1) gives conditional entropy at least

```math
              \sum_{i=2}^g\min(L,B_i-B_{i-1})-O(s).
```

This sum is at least $\sum_{j=2}^s\min(L,H(J_j-J_{j-1}))-O(s)$. Indeed, keeping only the first hit of each occupied bin loses at most its internal span in the scaled coordinates, at most two per bin. Dropping the heavily occupied bins loses at most $L$ per bin, since the new merged gap contributes at least the larger of the two old capped gaps. There are $O(sH)$ such bins and $HL=o(1)$. Replacing each retained hit by its bin start costs $O(1)$ per gap. The inequality therefore holds for every configuration compatible with the bin counts.

For any one interior gap $G=J_j-J_{j-1}$, stars and bars on the $s+1$ gaps of unused sites gives $\Pr(G>t)=\binom{n-t}{s}/\binom ns$ for integers $t\ge0$, with the numerator zero outside range. For $t=\lfloor vL/H\rfloor$ and fixed $0\le v\le1$, this tends to $e^{-bv}$. Indeed $t/n=O(1/s)$ and $s/n\to0$, so the logarithm of the product of the $s$ sampling ratios is $-st/n+o(1)$. Taking expectations and integrating over $0\le v\le1$ gives

```math
                    H_1(Z)\ge (1-e^{-b}-o(1))nH .
```

At the weight in the comparison $b=2$. This estimate uses the full uniform exact-weight law, including words with empty rows.
