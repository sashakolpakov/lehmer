# The coefficient cost of representing many binary places at one prime

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$. Let $Y$ be the number of subset sums of $1,x,\ldots,x^{n-1}$ and let $g=(\ln Y)/n$. Fix $0<\delta\le1$. Choose any $u\ne0$ and $v$ in the field and any set $J$ of at least $\delta n$ indices from $0,\ldots,n-1$. Represent each selected binary place by an integral row,

```math
      u2^j+v=\sum_{i=0}^{n-1} c_{ji}x^i\pmod p \quad(j\in J),
      \qquad E=\frac1n\sum_{j\in J}\sum_{i=0}^{n-1} c_{ji}^2 .
```

On every sequence of marked primes with $g\to0$, the representations satisfy

```math
                g\ln(1+E)\ge 2\delta(\ln2)^2-o(1).                    \tag{1}
```

The error is uniform in $u,v,J$ and the rows. There is no multiplicative-order or prime-density condition. Thus even the cheapest fixed positive fraction of the binary places needs exponentially large mean squared coefficient length at a slow multiplier. Equivalently, if at least $\delta n$ places admit rows of squared length at most a fixed $K$, then $g$ is bounded below by a positive constant depending only on $K,\delta$. Different rows can reuse any original sites. Uniform positivity of $g$ over all eligible multipliers remains open.

## Comparing two fair words in an abelian group

Take any $n$ elements $a_i$ of an abelian group. Use $Y$ for the support size of their binary subset sum. Let $b\ge1$ be the largest number of sites whose binary subset sums are all distinct, so $b\le\log_2 Y$. For an integer $L\ge1$, allowing each digit to run from zero to $L$ gives at most $Y L^b$ different sums. This is the general digit-box inequality with initial digit width two. [Digit-box inequality, (1)](../../research/lehmer-mahler-measure/how-the-dissociated-rank-changes-with-the-digit-width.md)

Let $d_j$ be any finite list in the group, and choose error terms $e_j$ and integers $c_{ji}$ with $d_j=e_j+\sum_i c_{ji}a_i$. Use independent fair bits $\xi_j$ and put $W=\sum_j\xi_jd_j$, $V=\sum_j\xi_j e_j$. Denote Shannon entropy in nats by $H$. With $E=n^{-1}\sum_{j,i}c_{ji}^2$ and $t=\ln(4n/b)$, we have the finite inequality

```math
   H(W)-H(V)\le \ln Y+
      b\ln\!\left(1+\sqrt{tnE/b}\right)+2b .                          \tag{2}
```

Both lists, the group and the errors can vary. To prove (2), put $Z_i=\sum_j\xi_j c_{ji}$ and $m_i=\mathbb E Z_i$. For each integer $L\ge1$ let $K_i$ be the nearest integer to $(Z_i-m_i)/(L+1)$, breaking ties toward the larger integer. Given $K_i$, the integer $Z_i$ is confined to a translated interval of $L+1$ consecutive integers. Hence, given all $K_i$, the sum $\sum_i Z_ia_i$ has at most $YL^b$ possible values. The chain rule gives

```math
     H(W)-H(V)\le H(K)+\ln Y+b\ln L .
```

If $K_i\ne0$, then $|K_i|\le 2|Z_i-m_i|/(L+1)$. Independence gives $4\sum_i\mathop{\mathrm{Var}}Z_i=nE$. Thus $\mathbb E\sum_i K_i^2\le nE/(L+1)^2$. Comparing the law of $K$ to the product distribution with coordinate weights proportional to $\exp(-tk^2)$ gives

```math
 H(K)\le n\ln\vartheta(t)+tnE/(L+1)^2,\qquad
 \vartheta(t)=\sum_{k\in\mathbb Z}e^{-tk^2}.
```

This inequality follows from nonnegativity of relative entropy. Since $e^{-t}=b/(4n)\le1/4$, summing a geometric series gives $\ln\vartheta(t)\le3e^{-t}$. Take $L=\max(1,\lceil\sqrt{tnE/b}\rceil)$. The last bound on $H(K)$ is at most $2b$, proving (2).

Writing $\beta=b/n\le g/\ln2$, division of (2) by $n$ gives, for small $g$,

```math
     \frac{H(W)-H(V)}n
        \le \frac{g}{2\ln2}\ln(1+E)+O\!\left(g\ln(2/g)\right).        \tag{3}
```

Indeed $1+\sqrt{tE/\beta}\le (1+\sqrt{t/\beta})\sqrt{1+E}$ and $\beta\ln(1+\sqrt{t/\beta})=O(\beta\ln(2/\beta))$. In particular any varying source of entropy at least $hn$ above its errors forces $g\ln(1+E)\ge 2h\ln2-o(1)$ when $g\to0$.

## Applying the inequality to distinct binary places

Use $d_j=u2^j$ and $e_j=-v$ for $j\in J$. Then $H(V)\le\ln(n+1)$, as only the number of selected bits enters. The integer sum on the selected binary places has exactly $2^{|J|}$ equiprobable outputs between zero and $2^n-1$. Each residue has at most two such lifts since $2^n<2p$. Consequently $H(W)\ge(|J|-1)\ln2$. Substitution into (3) proves (1), with error $O(g\ln(2/g)+(\ln n)/n)$.

## Sharpness for distinct arbitrary lists

For the full set $J$, the constant $2(\ln2)^2$ in (1) is sharp among lists of $n$ distinct nonzero residues. Take integers $s\to\infty$ with $s\ln n=o(n)$. Include every $2^{sk}$ with $0\le sk<n$, and fill the remaining positions with distinct integers from $1$ through $2n$, avoiding the included places. At all sufficiently large primes the special places are distinct and less than $p$. If their number is $m=\lceil n/s\rceil$, their binary subset sums give at least $2^{m-1}$ residues by the same two-lift argument. The padding contributes at most $2n^2+1$ integer sums. Thus

```math
        (m-1)\ln2\le\ln Y\le m\ln2+\ln(2n^2+1),\qquad
        g=(\ln2+o(1))/s .
```

Each binary place $2^j$ equals an included place times $2^{j\bmod s}$, giving a representation with $E\le4^s$. The upper limit of $g\ln(1+E)$ is therefore at most $2(\ln2)^2$ and (1) gives the matching lower limit. A stronger leading constant for geometric lists would require an additional property of their powers.
