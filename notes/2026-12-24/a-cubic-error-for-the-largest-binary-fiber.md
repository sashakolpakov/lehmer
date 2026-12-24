# A cubic error for the largest binary fiber

## A finite upper bound

Let $\beta$ be an algebraic unit with $h=\ln M(\beta)>0$ sufficiently small. For any $t\ge1$ consider **any** law of signs $`S_i\in\{-1,1\}`$ for $`0\le i<t`$ such that the reading $`\sum_i S_i\beta^i`$ is constant. Write $\mu=\mathbb E S$ and use natural logarithms for entropy. Put

~~~math
               \lambda=\ln2-\frac1t\mathsf H(S).
~~~

There is an absolute $C$ such that

~~~math
     \boxed{\displaystyle
        \lambda\ge h-Ch^3+
          \frac{\|\mu\|_2^2+\mathbb E\|R\|_2^2}{4t}.}               \tag{1}
~~~

The residual $R$ is defined in (4) below. Thus at **every length**, every value of the binary sum has at most $\exp(t(\ln2-h+Ch^3))$ representations. Take the uniform law on its representations and replace each bit by twice the bit minus one. There is no degree or starting length restriction.

We also have, with $\ell=1-e^{-2h}$ and $\phi(u)=((1+u)\ln(1+u)+(1-u)\ln(1-u))/2$ extended by continuity,

~~~math
      \lambda\ge \frac{\ell}{2}+\frac{e^{-2h}}t
          \left(\sum_{i\lt t}\phi(\mu_i)
                         +\frac12\mathbb E\|R\|_2^2\right).          \tag{2}
~~~

This has a quadratic error at the leading term but a sharper dependence on the means. Both statements apply separately to the reversed word with $\beta^{-1}$. In particular the [finite test on high multiplicities (17)](how-many-multipliers-retain-exponentially-many-binary-representations.md#one-test-involving-only-finite-counts) imposes a small directional width on **one multiplier alone**, even when no large family is assumed.

## Exact prediction cost

Identify square-summable sequences starting at zero with their power series and extend finite vectors by zeros. Use the [contracting product](high-entropy-rounding-by-a-stationary-walk.md#a-triangular-matrix-from-one-end-of-a-word) over all conjugates $\gamma$ of $\beta$ of modulus below one. Write

~~~math
 A(z)=\prod_\gamma\frac{1-z/\gamma}{1-\bar\gamma z},\qquad
 M(z)=1-A(z)=\sum_{k\ge1}m_k z^k,\qquad a=e^{2h}-1 .
~~~

We use the same letters for multiplication operators. The coefficients are real. The boundary modulus of $A$ is $e^h$ by the unit norm, so $`A^*A=e^{2h}\mathrm{Id}`$ and

~~~math
         \sum_{k\ge1}m_k^2=a,\qquad |m_k|\le 2(e^h-1).                 \tag{3}
~~~

The first equality follows from $A(0)=1$. For the bound take the $`k`$th Fourier coefficient of the nonnegative function $\Re(e^h-A)$, whose mean is $e^h-1$.

Use the history of the signs in increasing order. Define

~~~math
    b_i=\mathbb E[S_i\mid S_0,\ldots,S_{i-1}],\qquad
    e_i=S_i-b_i,\qquad Y=M e,\qquad R=S-\mu-Ae .                     \tag{4}
~~~

Put $`B=\mathbb E\|b\|_2^2`$ and $`P=\|\mu\|_2^2+\mathbb E\|R\|_2^2`$. The key identity, including the entire infinite tail of $R$, is

~~~math
                 B=t\ell+e^{-2h}P.                                  \tag{5}
~~~

Indeed $b=\mu-Y+R$ and both $Y,R$ have mean zero. For each $`i<t`$, the series $`F_i=\mathbb E[e_iR]`$ starts strictly after $i$ because $R=b-\mu+Me$ has predictable coordinates through $i$. It vanishes at every $\gamma$ since all the words give the same reading at each conjugate, and $A(\gamma)=0$. Hence $`F_i=A G_i`$ for a square-summable series $`G_i`$ also starting strictly after $i$. This division is valid directly for rational functions here, since the only possible poles in the closed disk are removed by the vanishing and the conjugates are distinct. Thus

~~~math
      \langle z^i M,F_i\rangle
          =\langle z^i,F_i\rangle-e^{2h}\langle z^i,G_i\rangle=0 .
~~~

Summing gives $\mathbb E\langle Y,R\rangle=0$. Orthogonality of the martingale differences now gives $B=P+a(t-B)$, proving (5).

By the entropy chain rule $`t\lambda=\sum_i\mathbb E\phi(b_i)`$. The function $\phi(u)-u^2/2$ is convex, hence

~~~math
      t\lambda\ge B/2+\sum_i\big(\phi(\mu_i)-\mu_i^2/2\big).
~~~

Substitute (5) and use $\phi(u)\ge u^2/2$ to get (2).

## The fourth moment on the first $t$ sites

We may assume $\lambda\le h+2h^2$. Otherwise (2) gives $P/(4t)\le(e^{2h}/2)(\lambda-\ell/2)\le\lambda-h$ for small $h$, since $h-\ell/2\le h^2$. Under this assumption, (5) and $\phi(u)\ge u^2/2+u^4/12$ give

~~~math
        B\ll th,\qquad P\ll th^2,\qquad
                   \sum_{i\lt t}\mathbb E b_i^4\ll th^2 .               \tag{6}
~~~

For $j\ge0$ set $`s_j=\sum_{0\le i<\min(j,t)}m_{j-i}^2`$. Then $`s_j\le a`$ and $`\sum_j s_j=ta`$. On $j\ge t$ we have $`Y_j=R_j`$. Thus the loss from restricting to the original length is bounded by

~~~math
 \begin{aligned}
     \sum_{j\lt t}(a-s_j)
       &=\sum_{j\ge t}s_j\le\sum_{j\ge t}\mathbb E R_j^2+aB\ll th^2,
     \\ \sum_{j\lt t}s_j^2&\ge ta^2-O(th^3).
 \end{aligned}                                                        \tag{7}
~~~

Here $`\mathbb E Y_j^2=\sum_{i<\min(j,t)}m_{j-i}^2(1-\mathbb E b_i^2)`$.

We claim $`\sum_{j<t}\mathbb E Y_j^4\ge 3ta^2-O(th^3)`$. For $`i<j<t`$ put $`X_{ji}=\sum_{k<i}m_{j-k}e_k`$ and $`p_{ji}=m_{j-i}`$. Every $`X_{ji}`$ and $`Y_j`$ has fourth moment $O(h^2)$ and sixth moment $O(h^3)$ by conditional Hoeffding, since each centered increment $`e_k`$ has conditional range of length at most two and the squared weights sum to at most $a$. Explicitly the exponential moment at real $u$ is at most $\exp(u^2a/2)$ by iteration.

Telescope fourth powers of the partial sums defining $`Y_j`$. Conditional on the past, $`e_i`$ has mean zero, second moment $`1-b_i^2`$ and third moment $`-2 b_i(1-b_i^2)`$. Discarding the nonnegative fourth-increment term gives

~~~math
 \mathbb E Y_j^4\ge
        6\sum_{i\lt j}p_{ji}^2\mathbb E X_{ji}^2
       -6\sum_{i\lt j}p_{ji}^2\mathbb E(X_{ji}^2 b_i^2)
       -8\sum_{i\lt j}|p_{ji}|^3\mathbb E|X_{ji} b_i| .
~~~

Over $`j<t`$ the second sum costs $O(th^3)$, by Cauchy–Schwarz, since it is bounded up to a constant by $`ha\sum_i(\mathbb E b_i^4)^{1/2}`$. The third costs $O(th^3)$ as well, using (3) to bound it by $`O(h^{3/2}a\sum_i(\mathbb E b_i^2)^{1/2})`$ and then using (6).

In the first sum replacing $`\mathbb E X_{ji}^2`$ by $`\sum_{k<i}p_{jk}^2`$ has total error at most $6a^2 B$, since each omitted term contains $`p_{ji}^2 p_{jk}^2\mathbb E b_k^2`$ and the sum of the weights over $j,i$ at fixed $k$ is at most $a^2$. The resulting term equals

~~~math
          3\sum_{j\lt t}\left(s_j^2-\sum_{i\lt j}p_{ji}^4\right)
                          \ge 3ta^2-O(th^3)
~~~

by (7) and $`\max_k |m_k|^2\ll h^2`$. This proves the claim.

By convexity at $`-Y_j`$ and $`b_j=-Y_j+\mu_j+R_j`$,

~~~math
          \sum_{j\lt t}\mathbb E b_j^4\ge
                       3ta^2-O(th^3)-O(\sqrt{th^3 P}).
~~~

This uses the sixth moment estimate and $`\mathbb E\|\mu+R\|^2=P`$. Therefore

~~~math
       t\lambda\ge t(\ell/2+a^2/4)+e^{-2h}P/2
                                  -O(th^3)-O(\sqrt{th^3 P}).
~~~

Since $\ell/2+a^2/4=h+O(h^3)$, absorbing the last term into $P/8+O(th^3)$ proves (1) for all sufficiently small $h$.

## A necessary condition at every prime for just one multiplier

At an odd prime take $`n=\lceil\log_2p\rceil`$, $w=\lceil\sqrt n\rceil$, $m=n-w$, $x$ of order at least $n$, a fixed stride $r\ge2$ and $t=\lfloor n/r\rfloor$. Take $n$ sufficiently large. Write $`A_j(x)`$ for the ordinary binary sums on the first $j$ powers and $`q=\ln|A_m(x)|/t`$. Suppose the [high multiplicity condition (1)](how-many-multipliers-retain-exponentially-many-binary-representations.md#a-count-in-the-prime-cycle) holds at $\lambda=q+q^{3/2}$ with a nonempty alphabet. Thus in each output class, one center works for all independently chosen signed letters and zeros on the $m$ input sites, and every such target has at least $`\exp(t_a(\ln2-\lambda))`$ representations on its $`t_a`$ output sites. Consider the regime $q\to0$.

The [all-prime lift (20)–(21)](one-scalar-for-every-length-with-nearly-linear-padding.md#lifting-from-the-first-progression) supplies a nontorsion algebraic unit $\alpha$ of degree $`d=O_r(\sqrt n)`$ reducing to $x$, with $\beta=\alpha^r$ of the same degree. Put $H=\ln M(\alpha)$ and $h=\ln M(\beta)=rH$. Then for each fixed $K$,

~~~math
     h=q+O_r(n^{-1/2}\ln n)=q+o(q^K).                               \tag{8}
~~~

Indeed the lifting estimate gives $`nH\le\ln|A_n(x)|+O_r(1+w)`$, and the last $w$ bits cost at most $w\ln2$. Conversely $`|A_m(x)|\le(3m)^d e^{mH}`$ by packing the readings at $\alpha$. They lie in the coordinate balls of radii $`m\max(1,|\sigma\alpha|)^m`$ and different readings have difference of absolute norm at least one. Balls of radius $1/2$ in the maximum modulus norm thus have disjoint interiors and increase each radius by at most a factor $3/2$. Since $`rt=n+O_r(1)`$ this proves the first estimate. For the second use the [all-prime ordinary rate bound](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md), giving $`\ln|A_n(x)|\gg n/(\ln n)^3`$, and again remove the final $w$ bits.

Use the shortest output progression, dividing by $x^{r-1}$ before lifting its center $y$ and letters $c\in C$. Every representation of a given target has the same reading in the field of $\alpha$, and the affine identity lifts by [comparing changes at one site](neutral-width-at-the-binary-capacity.md#a-bound-for-all-directions). Thus for each input, uniform on its representations, the sign law on the $t$ powers of $\beta$ has entropy at least $t(\ln2-\lambda)$. Equations (2) and (8) give

~~~math
         \|\mu\|^2+\mathbb E\|R\|^2\le
            2t e^{2h}(\lambda-\ell/2)
                    \le 2t q^{3/2}(1+O(\sqrt q)).                    \tag{9}
~~~

The same conclusion holds in reverse order for every input. In particular let $f$ be any real linear functional in embedding coordinates and put $`y_0=y-\frac12\sum_{j<t}\beta^j`$. Then

~~~math
 \boxed{\displaystyle
  \left(|f(y_0)|+\sum_{i\lt m}\max_{c\in C}|f(c\alpha^i)|\right)^2
      \le \frac{tq^{3/2}}2(1+O(\sqrt q))
                                     \sum_{j\lt t} f(\beta^j)^2 .}      \tag{10}
~~~

Indeed choose every input letter and sign to give the displayed sum as the absolute functional value of the centered target. It equals $`|\sum_{j<t}\mu_j f(\beta^j)|/2`$, so (9) suffices. More generally at cost $\lambda=q+\eta$ with $\eta\ge0$ the factor on the right in front of the sum of squares can be taken as $t(\eta+O(q^3))$ by (1) and (8).

For example let $`d_0`$ be the number of neutral embeddings and $I=[\mathbb Z[\alpha]:\mathbb Z[\beta]]$. Even a single successful letter requires

~~~math
     \boxed{\displaystyle
       wH\ge d\ln(2r)+2\ln I+
           d_0\left(\frac34\ln(1/q)+\ln(2/\pi)\right)-o(d).}        \tag{11}
~~~

In fact at a neutral embedding $\sigma$ use $f(z)=\Re(e^{\mathrm i\theta}\sigma z)$ in (10) and average the square root over the angle. The left side after taking the square root averages to at least $`2m|\sigma c|/\pi`$ for any $c$, and the average of the square root of the sum on the right is at most $\sqrt{t/2}$. Therefore

~~~math
                |\sigma c|\le \frac{\pi t}{4m}q^{3/4}(1+O(\sqrt q)).
~~~

At every embedding with $`u=|\sigma\alpha|`$ we also have the [ordinary width estimate](neutral-width-at-the-binary-capacity.md#free-choices-every-w-positions)

~~~math
      |\sigma c|\le\frac{n\max(1,u)^w}{2m S_r(u)},\qquad
      S_r(u)=\sum_{k\lt r}u^k,\qquad
      \prod_\sigma S_r(|\sigma\alpha|)\ge r^d .
~~~

The new estimate at $u=1$ gains a factor at most $(\pi/2)q^{3/4}(1+O(\sqrt q))$ in this bound. Multiply over all embeddings and use $`|N(c)|\ge I^2`$ from the [conductor formula](the-conductor-and-the-density-of-binary-table-lags.md#the-conductor-and-the-two-norm-bounds), since $m\ge d$ and all $c\alpha^i$ belong to $\mathbb Z[\beta]$ for $`0\le i<m`$. This gives (11), as $\ln(n/m)=o(1)$.

Thus a positive neutral fraction forces $wH/d$ to grow at least on the scale $\ln(1/q)$ for such a multiplier. The estimates are uniform along the indicated prime sequences. They leave open the case of sufficiently large padding relative to the degree, as well as uniform exponential growth.

## A finite upper bound in an arbitrary polynomial quotient

The same argument has a version using only neighboring Gram determinants. This complements the [finite entropy rounding estimate (2)](finite-entropy-rounding-from-the-gram-determinants-of-a-word.md#the-finite-estimate).

Let $Q$ be monic integral of degree $D\ge1$ with constant coefficient $\pm1$, permitting repeated roots. Let $`F_Q(k)`$ denote the log covolume in its span of the lattice of integral multiples of $Q$ fitting in $k$ positions. For $t>j\ge D$, suppose

~~~math
               F_Q(j+1)-F_Q(j)\le 2h
~~~

where $h>0$ is now any sufficiently small parameter. For any law of signs on $t$ sites with one fixed reading modulo $Q$ we have

~~~math
    \boxed{\displaystyle
       t\ln2-\mathsf H(S)\ge F_Q(t)-F_Q(j)-Cth^3+
                        \frac{\|\mu\|^2+\mathbb E\|R_0\|^2}{4}.}      \tag{12}
~~~

Here $`R_0`$ is defined below. The assertion needs no hypothesis on sublattices of the dual.

Order the sites by decreasing exponent, with indices $1,\ldots,t$, and use this order for $`b_i,e_i,\mu`$ as in (4). Put $n=t-j$. For $i\le n$ let $`p_i`$ be the column of least Euclidean norm on later sites giving the same real remainder as site $i$, with zeros through $i$. Write $`P_0`$ for the $t$ by $n$ matrix with these columns, $J$ for insertion of $j$ final zeros, and $`B_0=J-P_0`$. As in [orthogonalizing the extra sites](finite-entropy-rounding-from-the-gram-determinants-of-a-word.md#orthogonalizing-the-extra-sites),

~~~math
    B_0^\top B_0=\mathop{\mathrm{diag}}(1+\lambda_i),\quad
    \lambda_i=\|p_i\|^2,\quad
    \tfrac12\ln(1+\lambda_i)=F_Q(t-i+1)-F_Q(t-i)\le2h .
~~~

Indeed every column of $`B_0`$ is a relation perpendicular to all later relations by minimality. Monicity gives an integral relation with leading coefficient one, so the norm of that column is the ratio of the two covolumes. The minimum norm cannot increase when more lower exponents are available, by shifting an existing representation.

Put $`M=J^\top P_0`$, with entries $`p_{ik}`$, and $`s_i=\sum_{k<i} p_{ik}^2`$ for $i\le n$. We need

~~~math
          s_i\ll h,\qquad |p_{ik}|\ll h\quad (k\lt i\le n).
~~~

Indeed $`T=(\mathrm{Id}-M)\mathop{\mathrm{diag}}(a_i)`$ with $`a_i=(1+\lambda_i)^{-1/2}`$ is a contraction by column orthogonality. Its rows have squared norm at most one, proving the first bound. The two by two compression on $k,i$ is also a contraction, with diagonal $`a_k,a_i`$, upper entry zero and lower entry $`-a_k p_{ik}`$. Nonnegativity of the determinant of identity minus its Gram gives $`a_k^2 p_{ik}^2\le(1-a_k^2)(1-a_i^2)`$, proving the second.

With $e'=J^\top e$, define

~~~math
    Y=P_0 e',\qquad R_0=b-\mu+Y,\qquad
    P=\|\mu\|^2+\mathbb E\|R_0\|^2,\quad
    B=\mathbb E\|b\|^2,\qquad C_4=\sum_{i\le t}\mathbb E b_i^4 .
~~~

For every $i\le n$, $`\mathbb E[e_i R_0]`$ is supported strictly after $i$ by predictability. It is a relation since
$`R_0=S-\mu-B_0 e'-(e-Je')`$,
and the last vector of innovations on the reserved sites is orthogonal in expectation to $`e_i`$. Thus $`\mathbb E[e_i R_0]`$ is perpendicular to $`p_i`$. This proves

~~~math
             B=P+\sum_{i\le n}\lambda_i(1-\mathbb E b_i^2).          \tag{13}
~~~

By the entropy chain rule the left side of (12) is at least $`B/2+C_4/12`$. If $`C_4`$ exceeds a sufficiently large constant times $th^2$, the term $`C_4/12`$ already pays for $`\sum_{i\le n}\lambda_i\mathbb E b_i^2/2\ll h\sqrt{t C_4}`$. Then (13) proves (12) since $`\ln(1+\lambda_i)\le\lambda_i`$. Otherwise $`C_4\ll th^2`$ and $B\ll th$.

Telescope fourth powers on rows $i\le n$ as above. This gives

~~~math
              \sum_{i\le n}\mathbb E Y_i^4
                     \ge 3\sum_{i\le n}s_i^2-O(th^3).               \tag{14}
~~~

To spell out the uniformity, every partial row sum has fourth moment $O(h^2)$ and sixth moment $O(h^3)$ by the row bound. The two error sums in the telescope are bounded up to absolute factors by $`h^2\sum_k (\mathbb E b_k^4)^{1/2}`$ and $`h^{5/2}\sum_k (\mathbb E b_k^2)^{1/2}`$ respectively, since each column has squared norm $O(h)$ and each entry in the first $n$ rows is $O(h)$. Both bounds are $O(th^3)$. Replacing the earlier innovation variances by one costs at most $`6(\max s_i)(\max\lambda_i)B`$, and $`\sum_{i,k\le n}p_{ik}^4\ll th^3`$. This proves (14).

Convexity at $`-Y_i`$ now gives $`C_4\ge 3\sum_{i\le n}s_i^2-O(th^3+\sqrt{th^3P})`$. Also $`\mathbb E Y_i^2\le s_i`$ on these rows, so expanding $`b=-Y+\mu+R_0`$ gives

~~~math
        \sum_{i\le n}\lambda_i\mathbb E b_i^2
          \le\sum_{i\le n}\lambda_i s_i+O(hP+\sqrt{th^3P}).
~~~

This uses $`\max\lambda_i\ll h`$ and $`\sum_{i\le n}s_i\ll th`$. Combining with (13) and absorbing the terms involving $P$ leaves

~~~math
      \frac B2+\frac{C_4}{12}\ge
         \frac P4+\sum_{i\le n}\left(
             \frac{\lambda_i}{2}-\frac{\lambda_i s_i}{2}
                          +\frac{s_i^2}{4}\right)-O(th^3).
~~~

Each summand is at least $`\lambda_i/2-\lambda_i^2/4`$, hence at least $`\tfrac12\ln(1+\lambda_i)-O(h^3)`$. Summing proves (12). The square completion avoids any need to compare row and column norms at the last few sites.
