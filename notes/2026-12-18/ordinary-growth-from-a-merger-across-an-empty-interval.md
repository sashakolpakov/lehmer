# Ordinary growth from a merger across an empty interval

Let $p$ be prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. Write $S_j$ for the set of binary subset sums of $1,x,\ldots,x^{j-1}$ and $c_j$ for the probability that two independent fair binary words on these sites agree. Fix $A\ge1$ and $0<\eta<1/2$.

Suppose $c_m/c_{m-1}\ge1/2+\eta$ at some width $2\le m\le n/(\ln n)^5$. Among the first $\lfloor An\rfloor$ positions, take any two intervals separated by at least

```math
                   G=\lceil 10^4 m(\ln(2m))^3\ln(2An)\rceil
```

unused positions. Suppose two **different pairs of endpoint values** on these intervals have the same sum. At every sufficiently large prime satisfying both tests,

```math
 \frac{\ln|S_n|}{n}\ge
 \min\left\{I\left(\frac{\ln2}{A}\right),\,
                  \frac{\ln2}{B}I(B)\right\}-o_{A,\eta}(1),
 \qquad B=\tfrac12\ln(1-2\ln(2\eta)).
 \tag{1}
```

Here $I(u)=((1+v)\ln(1+v)+(1-v)\ln(1-v))/2$ with $v=\sqrt{1-e^{-2u}}$. The conclusion also holds with the short test $\ln|S_m|/m\le\ln2-\eta$, taking $B=I^{-1}(\ln2-\eta)$. Each bound is positive. If $B<(\ln2)/A$, the two observations cannot occur together at sufficiently large primes. The gap length is $o(n)$ uniformly in the stated range of $m$.

## The short observation

Either test supplies a collision of two different words. Without one $|S_m|=2^m$ and $c_m/c_{m-1}=1/2$. Trim their signed difference and choose an irreducible factor $P$ vanishing at $x$ modulo $p$. Its root $\alpha$ is an algebraic unit of degree $d<m$. Jensen and Parseval give $H=\ln M(P)\le\tfrac12\ln m$. A cyclotomic factor of conductor $r$ would have $r\ge n$ because $x^r=1$. Also $r/\varphi(r)\le\omega(r)+1\le1+\log_2 r$, by ordering the distinct prime divisors and bounding the $`i`$th Euler factor by $(i+1)/i$. Thus $\varphi(r)\ge n/(1+\log_2n)>m$ for large $n$. The unit is nontorsion.

For a signed word $F$ at width $j$, a nonzero $F(\alpha)$ has absolute norm at most $j^d e^{(j-1)H}$. This norm is a multiple of $p$ whenever $F(x)=0$. At $j\le m$ its logarithm is at most $(3/2)m\ln m=o(\ln p)$, so the binary equality partitions through $m$ agree at $x$ and $\alpha$. The native single-word collision ratio is at most $(1+\exp(-(e^{2H}-1)/2))/2$. The native log support per site is at least $I(H)$ at every width. Applying the appropriate inequality yields $H\le B$. The function $I$ increases from zero to $\ln2$ and is concave. [Single-word collision ratio](a-width-independent-collision-ratio-for-a-fixed-number-of-binary-words.md) · [Native support and concavity](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## The later merger

Subtract representatives of the two pairs. The signed differences on the intervals sum to a word $F$ with $F(x)=0$, and both partial values are nonzero. Let $s$ be the first position in the second interval and $W=\lfloor An\rfloor$. If $F(\alpha)=0$, the second partial value divided by $\alpha^s$ is a nonzero algebraic integer $y$. At a conjugate $z$ with $|z|\le1$ the terms of the second interval bound its modulus by $W$. For $|z|>1$ use the negative of the first partial value divided by $z^s$, of modulus at most $W|z|^{-G}$. Hence $1\le |N(y)|\le W^d e^{-GH}$.

For $d\ge3$, Voutier gives $H>\frac14(\ln\ln d/\ln d)^3>10^{-4}/(\ln(2m))^3$. A nontorsion quadratic unit has measure at least the golden ratio, by its integral trace and norm. A rational unit is torsion. Thus $GH>d\ln W$, a contradiction. The norm of $F(\alpha)$ is consequently nonzero and divisible by $p$, giving $(W-1)H+d\ln W\ge\ln p$ and $H\ge(\ln2)/A-o_A(1)$. The degree bound from the short window works even when the later merger uses dense words on both intervals. [Voutier's height bound](https://arxiv.org/abs/1211.3110) · [Native gap estimate](../../research/lehmer-mahler-measure/what-a-gap-in-a-modular-power-relation-forces.md#pointwise-bounds-at-every-prime)

For $`t=\min\{n,\lfloor(\ln p-d\ln n-1)/H\rfloor\}`$, the same norm argument transfers all native binary partitions through $t$. Hence $\ln|S_n|\ge tI(H)$. Since $d\ln n=o(n)$, this gives the rate $`\min\{I(H),(\ln2)I(H)/H\}-o_{A,\eta}(1)`$. Use the lower bound on $H$ in the first entry and $H\le B$ in the second, where $I(u)/u$ is decreasing. This proves (1).

For any number of intervals separated by $G$, failure of injectivity on tuples also suffices. Subtract two colliding tuples and cut after the first interval with a nonzero difference. The remaining differences form a single signed word supported beyond the gap.

## An infinite family at three times the ordinary width

Take $A=3$ and any sufficiently large prime with a root $x$ of $T^2-T-1$. These include the primes $p\equiv1\pmod5$. Write $\phi=(1+\sqrt5)/2$. A return $x^r=1$ gives $p\le4\phi^r$, hence the order exceeds $n$ for large $p$. At $m=3$ the eight native words have one double endpoint and six singletons, giving $|S_3|=7$ and $c_3/c_2=5/8$.

All binary partitions through $n$ transfer, since $n^2\phi^{n-1}<p$ eventually. The $\lceil n/2\rceil$ even positions give $2^{\lceil n/2\rceil}$ distinct native endpoints since $\phi^2>2$. Thus $|S_n|^2\ge2^n>p$. Two length-$`n`$ intervals with this gap of $G=O(\ln n)$ fit through $3n$, and their endpoint pairs must merge by pigeonhole. Whether arbitrary eligible multipliers satisfy a positive ordinary growth bound remains open.
