# One set of frequencies with small sums under many power shifts

Let $p$ be a prime, $x\in\mathbb F_p^\times$, and $n\ge6$. Suppose a nonempty set $E\subseteq\mathbb F_p$ satisfies

```math
 \frac{1}{n|E|}\sum_{a\in E}\sum_{i=0}^{n-1}\cos(2\pi a x^i/p)\ge\frac12.
```

Put $L=1+\ln(p/|E|)$, suppose $L\le n$, and fix any $`u\ge\max\{\ln4,\ln(\mathrm e n/L)\}`$. There is a single set $C\subseteq E$ of size at least $|E|\exp(-O(Lu))$ with the following property. For any set $V\subseteq\mathbb F_p$, let $\Sigma_{d,Q}(V)$ consist of sums of at most $Q$ terms of the form $\pm x^i v$, with each $v\in V$ and $0\le i\le d$ chosen independently. Simultaneously for all integers $d\ge0$, $Q\ge1$,

```math
 |\Sigma_{d,Q}(C-C)|\le |C|(2Q)^{O(L)}\exp(O(Lud/n)).                 \tag{1}
```

Moreover, for some $4n/3-1\le m\le5n/3$ and $e^{-5u/3}\le r\le e^{-4u/3}$, the entire set on the left lies in

```math
 B_{(m-d)_+}(2Qr),\qquad B_k(v)=\{a:\|a x^j/p\|_{\mathbb R/\mathbb Z}\le v\text{ for }0\le j\lt k\}.
```

Here $z_+=\max(z,0)$ and $B_0(v)=\mathbb F_p$. In particular, if $d\le m-n$, all the first $n$ phases stay in the indicated arc. For $L=o(n)$ and $u=\sqrt{n/L}$ the set $C$ retains at least $|E|\exp(-O(\sqrt{nL}))$ frequencies. With $d\le n/u$ and fixed $Q$, its shifted sums grow by a factor at most $\exp(O_Q(L))$. Their phases on all $n$ sites are within $2Qe^{-4u/3}$ of zero once $n/L$ is sufficiently large. All constants in the finite statement are absolute.

## Controlling the volume at twice the original width

Write $b_k$ for the maximum number of positions among the first $k$ powers with distinct binary subset sums, and $Y_k$ for the number of all binary subset sums there. At least $|E|/3$ frequencies have cosine average at least $1/4$, since each cosine average is at most one. The character-sum bound at threshold $1/4$ gives $|E|/(3p)\le e^{-b_n/64}$, hence $b_n=O(L)$. The binary Sauer bound gives $\ln Y_n\le b_n\ln(\mathrm e n/b_n)$. The two half-windows show $b_{2n}\le2b_n$ and $Y_{2n}\le Y_n^2$. [Character-sum bound (6) and the binary Sauer bound](two-multipliers-with-matching-short-fourier-spectra-and-different-global-growth.md#fixing-the-threshold-and-reducing-to-one-character-sum)

For any $0<v\le1/4$ the compactly supported Fourier test on these $2n$ sites gives

```math
 \frac{|B_{2n}(v)|}{p}\ge Y_{2n}^{-1}\left(\frac{cv}{\ln(4n/b_{2n})}\right)^{b_{2n}}.
```

With $v=e^{-2u}$ this implies

```math
 K:=1+\ln\frac p{|B_{2n}(e^{-2u})|}\ll Lu.                            \tag{2}
```

Indeed, $z\ln(2\mathrm e n/z)$ increases on $0<z\le 2n$. Thus both $\ln Y_{2n}$ and $b_{2n}\ln\ln(4n/b_{2n})$ are at most $O(L\ln(\mathrm e n/L))$, also when $L$ is a positive fraction of $n$. [Full-window Fourier test, formula (1)](../../solved-conjectures/research/lehmer-mahler-measure/many-independent-frequencies-put-every-power-in-one-short-arc.md)

## Choosing the window and radius together

For $0\le s\le1$ set $m(s)=\lfloor n(1+s)\rfloor$, $r(s)=e^{-u(1+s)}$ and $g(s)=\ln(p/|B_{m(s)}(r(s))|)$. The function $g$ is nondecreasing with total variation at most $K$. There exists $`s_*\in[1/3,2/3]`$ such that

```math
 |g(s)-g(s_*)|\le 100K|s-s_*|\qquad(0\le s\le1).                    \tag{3}
```

For a proof, extend $g$ constantly beyond the endpoints and let $\mu$ be its variation measure, including the jumps. Each closed interval $[a,b]$ has $\mu([a,b])\ge g(b)-g(a)$, regardless of the value chosen at a jump. The set of centers $`s_*`$ for which a centered closed interval of radius $v>0$ has mass exceeding $100Kv$ has length at most $1/5$. Indeed, enlarge each such interval slightly to an open interval of mass greater than $40K$ times its length. A disjoint subfamily whose fivefold dilates cover the centers gives total covered length at most $5\mu(\mathbb R)/(40K)\le1/8$. This also gives the stated weaker bound $1/5$. A center outside this set in the middle third satisfies (3), by taking $`v=|s-s_*|`$.

Use $`m=m(s_*)`$, $`r=r(s_*)`$ and $B=B_m(r)$. Then $|B|\ge pe^{-K}$. For any integer $d\ge0$ and real $q\ge1$ set $`v=\max\{d/n,(\ln q)/u\}`$. If $`v\le s_*`$, the window at $`s_*-v`$ has at most $m-d$ sites and radius at least $qr$. Therefore (3) bounds the larger set as follows. If $`v>s_*`$ the same bound follows from $\ln(p/|B|)\le K$ and $v\ge1/3$.

```math
 \ln\frac{|B_{(m-d)_+}(qr)|}{|B|}\le 100K\max\{d/n,(\ln q)/u\}.      \tag{4}
```

In the other direction, for each integer $0\le d\le n/3$, the window at $`s_*+d/n`$ has exactly $m+d$ sites and radius at most $r$. Its size and (3) give

```math
 \frac{|\bigcap_{j=0}^d x^{-j}B|}{|B|}
 =\frac{|B_{m+d}(r)|}{|B|}\ge\exp(-100Kd/n).                         \tag{5}
```

Indeed the indices tested by these translates have union $[0,m+d)$ in the integers. Meanwhile $\bigcup_{j=0}^d x^jB\subseteq B_{(m-d)_+}(r)$, so (4) bounds the growth of the union by the reciprocal of the lower bound in (5). Thus for $d=o(n/(Lu))$, a proportion $1-o(1)$ of $B$ stays in $B$ through *every* one of the first $d$ power shifts. There is also additive invariance. For every $\delta>0$ the whole sum $B+B_m(\delta r)$ occupies at most $\exp(O(L\ln(1+\delta)))|B|$ points by (4). Both estimates use this same $B$.

## Passing to differences in the prescribed frequency set

Averaging over translates of $B$ gives some $a$ with $C=E\cap(a+B)$ of size at least $|E||B|/p$. The set $B$ is symmetric, so $C-C\subseteq B+B$. Each sum from $\Sigma_{d,Q}(C-C)$ thus uses at most $2Q$ shifted entries of $B$. At each tested site $0\le j<m-d$, every individual phase comes from an index $j+i<m$ in the original ball. The triangle inequality on the circle puts the entire sumset in $B_{(m-d)_+}(2Qr)$. Apply (4), then $|B|/|C|\le p/|E|$ and (2), to obtain (1).

The dependence on the number of summands is necessary already with $L$ bounded. For $x=1$ take $`E=\{a:\|a/p\|\le1/6\}`$. Any cluster in a translate of $B_m(r)$ has $|C|\le 2pr+1$. The Cauchy–Davenport inequality gives $`|Q(C-C)|\ge\min\{p,2Q(|C|-1)+1\}`$. In the range $|C|\ge2$ and $Q(2pr+1)\le p$ this is at least $Q|C|$. This example concerns unrestricted multipliers. For high-order multipliers, (1) supplies a necessary structure for a dense cosine tail. It leaves open whether such tails have exponentially small density at logarithmic width.
