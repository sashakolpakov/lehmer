# The volume gained by appending a short block of powers

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with minimal polynomial $P$ and $H=\ln M(P)$. Write $v_j$ for the coefficient column of $\alpha^j$ in the power basis. Put

~~~math
     Z_\alpha(N)=\sum_{0\le j_1<\cdots\lt j_d\lt N}
                     |\det(v_{j_1},\ldots,v_{j_d})|,
     \qquad F_\alpha(T)=\frac1d\ln Z_\alpha(Td).
~~~

Use integers $T,b\ge1$. The [fixed-ratio Abel threshold (2)](the-exact-abel-threshold-at-a-fixed-number-of-positions-per-dimension.md#the-formula) satisfies $\Theta(T)=\inf_\alpha F_\alpha(T)$ for sufficiently large $T$ and $\Theta(T)/T\to h=\inf_\alpha H$.

## A bound for every block

For an absolute $C$ and all sufficiently large $T$ put

~~~math
      A= H+C\frac{\ln T+F_\alpha(T)-(T-1)H}{T\ln T}.
~~~

Uniformly in $d,\alpha$ and $b$,

~~~math
 \boxed{\displaystyle
     0\le F_\alpha(T+b)-F_\alpha(T)
        \le\begin{cases}
            2\sqrt{2bA},&2bA\le1,
            \\ 4bA,&2bA>1 .
           \end{cases}}                                              \tag{1}
~~~

For every $b$ one also has the bound $bA+\tfrac12\ln(\mathrm e(1+b))$. Both estimates hold with $A$ replaced by $3F_\alpha(T)/T$ for all $T\ge9$. The version separating $H$ shows that if $F_\alpha(T)=O(T)$ and $H=o(1)$ as $T\to\infty$, then every next block of $bd$ columns with $bH=o(1)$ and $b=o(\ln T)$ multiplies the volume by at most $\exp(o(d))$.

Consequently, with absolute constants,

~~~math
      0\le\Theta(T+b)-\Theta(T)
          \le 2\sqrt{6b\,\frac{\Theta(T)}T}
                         + 12b\,\frac{\Theta(T)}T .                  \tag{2}
~~~

In particular

~~~math
      \boxed{\displaystyle
        h=0\quad\Longleftrightarrow\quad
                 \Theta(T+1)-\Theta(T)\longrightarrow0 .}           \tag{3}
~~~

Thus a fixed positive gain on an unbounded sequence of single steps suffices for a linear lower bound. A zero limiting slope alone would only give vanishing gains on average. The uniform estimate rules out occasional fixed gains in that case.

## Exchanging columns of an old basis

For a real rank-$`d`$ matrix $V$ of size $d$ by $N$ and a matrix $U$ of $bd$ new columns, denote the sum of absolute maximal minors by $Z$. Apply $(VV^{\mathsf T})^{-1/2}$ to both matrices. This leaves $Z(V,U)/Z(V)$ unchanged. In the resulting coordinates write

~~~math
    VV^{\mathsf T}=I_d,\qquad
    \gamma=\max_i\|V_i\|_2^2,\qquad
    \lambda=\frac1d\ln\det(I_d+UU^{\mathsf T}),\qquad
    C_0=V^{\mathsf T}U .
~~~

Here $V_i$ denotes a column. Give each old $d$-element basis $B$ probability $|\det V_B|/Z(V)$, and let $C_B=V_B^{\mathsf T}U$ be the corresponding rows of $C_0$. Then

~~~math
      \frac{Z(V,U)}{Z(V)}
       \le\mathbb E_B\sum_{r=0}^d
            \sum_{\substack{I\subseteq B,\ J\subseteq[bd]\\ |I|=|J|=r}}
                         |\det (C_0)_{I,J}| .                         \tag{4}
~~~

Indeed fix $d-r$ old columns $S$ and $r$ new ones $J$. Substitute $U=VC_0$ and expand the determinant. The coefficient for an $r$-subset $I$ of old columns is the corresponding minor of $C_0$ up to sign. Terms meeting $S$ vanish. After the triangle inequality group the terms by $B=S\cup I$. Each specified $B,I,J$ has just one $S$, proving (4). The empty minor is one.

For $z\ge1$ use Cauchy–Schwarz with weights $z^r$ in (4). The sum of the weighted squares is

~~~math
      \det(I_{bd}+zC_B^{\mathsf T}C_B)
         \le \det(I_{bd}+zU^{\mathsf T}U)\le e^{z\lambda d}.
~~~

Here $V_BV_B^{\mathsf T}\preceq I_d$ and $\ln(1+zx)\le z\ln(1+x)$ for $x\ge0$. This gives

~~~math
   \frac1d\ln\frac{Z(V,U)}{Z(V)}
       \le\frac{z\lambda}2+
          \frac1{2d}\ln\sum_{r=0}^d\binom dr\binom{bd}r z^{-r}.
                                                                        \tag{5}
~~~

At $z=1$ the sum equals $\binom{(1+b)d}d\le(\mathrm e(1+b))^d$.

One gains a factor from the small old columns by treating each $r$ separately. For $r\ge1$ the squared operator norm of the $`r`$th exterior power of $V_B^{\mathsf T}$ is at most $(d\gamma/r)^r$. Indeed the sum of squared singular values is at most $d\gamma$, and the largest $r$ give that product bound by the arithmetic-geometric mean inequality. The sum of squares of the $r$-minors of $C_B$ is the squared Frobenius norm of the corresponding exterior power. It is therefore bounded by $(d\gamma/r)^r$ times the sum of squares of the $r$-minors of $U$. The latter sum is at most $z^{-r}e^{z\lambda d}$ by the determinant expansion above.

By Cauchy–Schwarz the sum of absolute $r$-minors in (4) is thus at most

~~~math
    e^{z\lambda d/2}
       \left(\binom dr\binom{bd}r\left(\frac{d\gamma}{rz}\right)^r\right)^{1/2}
        \le e^{z\lambda d/2}\left(\frac{x^r}{r!}\right)^{3/2},
        \qquad x=d(b\gamma/z)^{1/3}.
~~~

Use $r!\le r^r$ in the second inequality. The right side also bounds the term for $r=0$. Summing and using $\sum_r (x^r/r!)^{3/2}\le e^{3x/2}$ proves

~~~math
   \boxed{\displaystyle
       \frac1d\ln\frac{Z(V,U)}{Z(V)}
            \le\frac{z\lambda}2+\frac32(b\gamma/z)^{1/3}
                          \qquad(z\ge1).}                              \tag{6}
~~~

## Bounding both parameters by one Gram increment

Return to the powers, in the original coordinates. Put $G_n=\sum_{j<n}v_jv_j^{\mathsf T}$. Write $D(l)$ for the log Euclidean volume of the first $l$ shifts of $P$ as coefficient vectors, with $D(0)=0$, and $E(l)=D(l)-lH$. Then

~~~math
      \tfrac12\ln\det G_n=D(n-d)\le\ln Z_\alpha(n)
                                    \qquad(n\ge d).                    \tag{7}
~~~

Indeed the shift columns form an integer basis of the relation kernel by monic division. The first $d$ coordinate vectors complete them to a unimodular basis. Projecting those $d$ vectors off the shifts gives volume $e^{-D(n-d)}$. Evaluation in the power basis takes this projected basis to the standard basis, so its volume multiplier on the orthogonal complement is $e^{D(n-d)}$. This is $\sqrt{\det G_n}$. Cauchy–Binet gives the inequality.

The differences $D(l)-D(l-1)$ decrease weakly. In orthogonalization, shifting the preceding approximation and allowing one additional earlier column cannot increase the residual norm. Each residual polynomial is $P$ times a monic polynomial, so Jensen and Parseval give residual norm at least $e^H$. Thus $E$ is nonnegative, nondecreasing and concave on the integers.

Take $N=Td$ and $l=\lfloor N/2\rfloor-d$. For all sufficiently large $T$ we have

~~~math
       D(l)-D(l-1)
           \le H+C\frac{E(N-d)+d\ln T}{N\ln T}\le A .                 \tag{8}
~~~

For the first inequality take $k=\lfloor l/2\rfloor$ in the [width comparison (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). In the notation there the continuous maximum $L(j)$ lies between $E(j)$ and $E(j)+d/2$. Its increase from $k$ to $l$ is $O((E(k)+d)/\ln(k/d))$, since the energy at $k$ is at most $2L(k)$ and $l/k$ is bounded. Hence

~~~math
      E(l)-E(k)\ll (E(N-d)+d)/\ln T+d .
~~~

The last $d$ accounts for the comparison of $L$ and $E$. By concavity $E(l)-E(l-1)\le(E(l)-E(k))/(l-k)$, and $l-k\asymp N$. This proves the first inequality of (8). The second follows from (7).

An alternative requiring only (7) and concavity is

~~~math
       D(l)-D(l-1)\le\frac{D(l)}l\le\frac{d F_\alpha(T)}l
                                    \le\frac{3 F_\alpha(T)}T
                                  \qquad(T\ge9).
~~~

Indeed $l\ge N/3$ in this range. Either bound can be used for $A$ in the rest of the argument.

Now take $V$ to be the first $N$ columns and $U$ the next $bd$, applying the common coordinate change in the exchange argument. Telescoping (7) and using (8) gives

~~~math
       \lambda=\frac2d\big(D(N+bd-d)-D(N-d)\big)\le2bA .              \tag{9}
~~~

For each old column $v_j$ choose a consecutive interval of the old word having that column as an endpoint and length $m\ge\lfloor N/2\rfloor$. Let $G$ be the sum of the outer products in this interval. Since multiplication by $\alpha$ is unimodular in the power basis, the determinant for any interval equals the determinant for the initial interval of the same length. By inverse order and the rank-one determinant identity,

~~~math
 \begin{aligned}
    v_j^{\mathsf T}G_N^{-1}v_j
       &\le v_j^{\mathsf T}G^{-1}v_j
        =1-\frac{\det G_{m-1}}{\det G_m}
       \\ &=1-\exp\big(-2(D(m-d)-D(m-d-1))\big)\le 2A .
 \end{aligned}
~~~

The left side is the squared norm after the common coordinate change. Thus $\gamma\le2A$. Use (6) with $z=(2bA)^{-1/2}$ if $2bA\le1$ and with $z=1$ otherwise. This gives (1). The alternative bound follows from (5) at $z=1$.

## A single step of the threshold

Fix $T,b$. Apply (1) with $A=3 F_\alpha(T)/T$ to units with $F_\alpha(T)$ tending to $\Theta(T)$, bounding $\Theta(T+b)$ above by $F_\alpha(T+b)$ for each of them. Bound the two cases in (1) by the sum of their right sides. Taking the limit and using monotonicity proves (2). This requires no common minimizer at the two widths.

If $h=0$, the limit $\Theta(T)/T\to0$ and (2) imply (3) in the forward direction. More generally the difference in (2) tends to zero for every integer $b=b(T)$ with $b\Theta(T)=o(T)$. Conversely if the single steps tend to zero then their Cesàro means tend to zero, so $\Theta(T)/T\to0$. Establishing a strictly positive upper limit of the single steps remains open.
