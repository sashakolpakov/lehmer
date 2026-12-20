# The singular values of several binary steps

Let $p$ be an odd $n$-bit prime and let $x$ have order at least $n$ modulo $p$. Define

~~~math
       S_j=\left\{\sum_{i=0}^{j-1}e_i x^i:e_i\in\{0,1\}\right\},
       \quad S=S_n,\quad s=|S|,\quad K=|S+S|/s .
~~~

Use the **unnormalized** adjacency matrix $M$ on $S$, with columns indexed by starting vertices. Its entry at $(b,a)$ is one when $b=xa$ or $b=xa+1$, and zero otherwise. Thus $M^m$ counts paths staying in $S$ throughout. Write $D_0$ for the fraction of zero columns of $M$.

We prove a spectral restriction on graphs approaching zero in the [one-step criterion](the-last-binary-step-that-can-return.md#a-criterion-using-just-the-vertices-of-outdegree-zero). At growing times $m$ with $mD_0\to0$, almost all singular values of $M^m$ are positive, and their logarithms have Gaussian fluctuations of order $\sqrt m$ about **zero**. At the same time the operator norm is asymptotic to $2^m$. The mechanism is an exact relation between the Fourier densities of the two vectors of a singular pair.

## The finite estimates

Assume $s^{68}\le2^n$ and $K\le B$. For every fixed $B\ge1$ there are constants $C_B,\gamma_B>0$ and a starting width $N_B$ such that the following holds at every $n\ge N_B$. There is a nontorsion algebraic unit $\beta$ reducing to $x$ of degree $d\le16\ln B$ and log measure $H<(\ln2)/68$. Simultaneously for $1\le m\le d$ put

~~~math
       a=|S_{n-m}|,\qquad h_m=\mathop{\rm rank} M^m,\qquad
       \epsilon_B(n)=C_B n^{-\gamma_B}.
~~~

Then

~~~math
 \begin{aligned}
    |D_0-(1-e^{-H})|&\le\epsilon_B(n),\qquad
    |e^{mH}a/s-1|\le\epsilon_B(n),
    \\ 1&\le h_m/a\le1+\epsilon_B(n),
    \qquad
    2^m\sqrt{a/s}\le\|M^m\|_{2\to2}\le2^m .
 \end{aligned}                                                       \tag{1}
~~~

Let $Z_m$ be the logarithm of a uniformly selected **positive** singular value of $M^m$, counted with multiplicity. Write $v=\pi^2/12$, $\Phi$ for the standard normal distribution function and $C$ for an absolute constant. We have

~~~math
 \boxed{\displaystyle
  \sup_t\left|\Pr\left\{\frac{Z_m}{\sqrt{mv}}\le t\right\}-\Phi(t)\right|
     \le \frac{s}{a}-1+C\frac{\ln(2m)}{\sqrt m}+\epsilon_B(n).}         \tag{2}
~~~

Even if $s/a$ is large, the following bounds hold at all $u>0$ with $J_m(u)=\min(u^2/(18m),u/4)$,

~~~math
       \Pr\{Z_m\le-u\}\le e^{-J_m(u)}+\epsilon_B(n),\qquad
       \Pr\{Z_m\ge u\}\le (s/a)e^{-J_m(u)}+\epsilon_B(n).              \tag{3}
~~~

## The columns on which every word fits

The [unit witness and fixed-cap estimates](the-last-binary-step-that-can-return.md#a-criterion-using-just-the-vertices-of-outdegree-zero) supply $\beta$ and the first bound of (1). Take $N_B$ larger than $16\ln B$. For this fixed cap there are only finitely many possible minimal polynomials by the degree and measure bounds. At each of them every binary reading of length $n$ may be identified with its reduction, without new equalities. Indeed the absolute norm of any nonzero difference is at most $(2n)^d e^{nH}<p$ for large $n$. The same argument works at length $n+m$ uniformly for $m\le d$. Write

~~~math
              R_m=\frac{\#\{y\in S:x^m y+w\in S
                                           \text{ for some }w\in S_m\}}s .
~~~

The [pointwise result (1)](pointwise-binary-overlaps-by-replacing-the-last-block.md#the-relative-estimate), including its hyperbolic extension, gives both $a/s$ and $R_m$ equal to $e^{-mH}(1+O_B(n^{-\gamma_B}))$ for some $\gamma_B>0$. This uses $(\ln2)/68<\tfrac12\ln(49/48)$. Choose $C_B,N_B$ large enough for the estimate on $a/s$ and for $sR_m/a\le1+\epsilon_B(n)$, with $\epsilon_B(n)\le1/2$.

Restrict $M^m$ to the $a$ starting columns in $S_{n-m}$, obtaining a rectangular matrix $Q$. Every path from these columns stays inside $S$. Its full set of possible final vertices consists of a translated binary cube. In the order $\mathbb Z[\beta]$ write $A$ for the set representing $x^m S_{n-m}$ and $Y$ for the set representing $S$. We have

~~~math
      Y=A+\sum_{j=0}^{m-1}\{0,\beta^j\}.
~~~

The powers $1,\ldots,\beta^{m-1}$ extend to an integral basis of the order. In this basis $Q$ is convolution by the indicator of the unit binary cube in the first $m$ coordinates, restricted to inputs supported on $A$ with outputs supported on $Y$. In particular every column sums to $2^m$. This gives the lower operator norm in (1) by testing the constant vector on $A$. The upper norm follows since both row and column sums of $M$ are at most two.

The convolution is injective on finitely supported inputs since the Laurent polynomial ring is an integral domain. Hence $Q$ has rank $a$. A nonzero column of $M^m$ has a witness for $R_m$. There are thus at most $sR_m-a\le a\epsilon_B(n)$ additional nonzero columns. This proves the rank bounds. It also shows that the distributions of log positive singular values for $M^m$ and $Q$ differ by at most $\epsilon_B(n)$ on every half-line. Indeed $`M^m(M^m)^*`$ is $`QQ^*`$ plus a positive semidefinite matrix of rank at most $a\epsilon_B(n)$. By interlacing the count above any positive threshold increases by at most that rank. Changing the denominator from $a$ to $h_m$ gives the claimed bound, since the count increases and $a\le h_m\le a(1+\epsilon_B(n))$.

## A comparison on the character torus

The next argument applies to **every** finite nonempty $A\subset\mathbb Z^d$ and its expansion $Y$ by the first $m$ binary coordinates, with $a=|A|$ and $s=|Y|$. There is no degree or width limit in this step.

Let $u_i,w_i$ be orthonormal families of right and left singular vectors of $Q$, so $Q u_i=e^{\ell_i} w_i$ for $1\le i\le a$. Take Fourier transforms of their zero extensions on the character torus with Haar probability $d\theta$. Set

~~~math
     d\mu_i=|\widehat u_i|^2 d\theta,\qquad
     d\nu_i=|\widehat w_i|^2 d\theta,\qquad
     L=\sum_{j=1}^{m}\ln|1+e^{2\pi\mathrm i\theta_j}|.
~~~

Parseval makes these probability measures. Since the full convolution output is supported in $Y$, we have

~~~math
    d\nu_i=e^{2(L-\ell_i)}\,d\mu_i,\qquad
    \frac1a\sum_i d\mu_i=d\theta,\qquad
    \frac1a\sum_i d\nu_i\le\frac{s}{a}d\theta .                         \tag{4}
~~~

The last two relations follow by applying Parseval in the input basis and Bessel's inequality in the output space to the restriction of a character. Zero factors occur on Haar null sets.

Let $\ell$ be uniform on the list $\ell_i$. For any $w>0$ and real $t$,

~~~math
 \begin{aligned}
     \Pr\{\ell\le t\}&\le\Pr_\theta\{L\le t+w\}+e^{-2w},
     \\ \Pr\{\ell>t\}&\le(s/a)\Pr_\theta\{L>t-w\}+e^{-2w}.
 \end{aligned}                                                       \tag{5}
~~~

Indeed when $\ell_i\le t$, the $\mu_i$ mass of $L>t+w$ is at most $e^{-2w}$ by the first identity. Bound the remaining mass by summing over all $i$ using (4). For $\ell_i>t$ use the $\nu_i$ mass of $L\le t-w$ instead.

The summands of $L$ are independent copies of $X=\ln|1+e^{2\pi\mathrm i U}|$ for $U$ uniform on $[0,1]$. Its mean is zero and its variance is $v$. Indeed its cosine expansion has coefficients $(-1)^{j+1}/j$ for $j\ge1$ and zero constant term, by taking the $L^2$ limit of the logarithm series at radii tending up to one. Parseval gives $\frac12\sum_{j\ge1}j^{-2}=\pi^2/12$. Since $X\le\ln2$ and $|1+e^{2\pi\mathrm i U}|\ge4|U-1/2|$, we have $`\Pr\{X<-t\}\le e^{-t}/2`$ for $t\ge0$, so the absolute third moment is finite. Berry–Esseen bounds the distance between the distribution functions of $L/\sqrt{mv}$ and a standard normal by $O(1/\sqrt m)$. Use $w=\ln(2m)$ in (5), and bound the change in the normal distribution function by its bounded density times $w/\sqrt{mv}$. For the second inequality write $s/a=1+(s/a-1)$ and use the trivial probability bound in the excess term. This proves (2) after the interlacing comparison.

### Tails at larger times

Taking logarithms of the normalization identities in (4) and applying Jensen gives

~~~math
      \int L\,d\mu_i\le\ell_i\le\int L\,d\nu_i .
~~~

Indeed the left inequality follows from integrating $e^{2(L-\ell_i)}$ against $\mu_i$, the right one from integrating its reciprocal against $\nu_i$. Applying Jensen again to the exponential gives, for $\lambda\ge0$,

~~~math
   \mathbb E e^{-\lambda\ell}\le\mathbb E_\theta e^{-\lambda L},
   \qquad
   \mathbb E e^{\lambda\ell}\le (s/a)\mathbb E_\theta e^{\lambda L}.
~~~

For $|\lambda|\le1/2$, Taylor's inequality gives $\mathbb E e^{\lambda X}\le e^{9\lambda^2/2}$. In fact

~~~math
   \mathbb E[X^2 e^{|X|/2}]
       \le \sqrt2(\ln2)^2
           +\tfrac12\int_0^\infty (2t+t^2/2)e^{-t/2}\,dt <9 .
~~~

Use independence and Markov's inequality at $\lambda=\min(1/2,u/(9m))$ for the two tails, then interlace. This proves (3).

## Consequences near zero in the one-step problem

At one step the complete columns admit a particularly simple interpretation at the prime itself. Split $xS_{n-1}$ into maximal runs of consecutive residues modulo $p$. The expansion by $`\{0,1\}`$ adds exactly one point per run, so the run count is $s-|S_{n-1}|$. On a run of length $l$, the matrix $`Q^*Q`$ has diagonal two, ones immediately off the diagonal, and all other entries zero. Different runs have disjoint output sets. The singular values on this run are therefore

~~~math
                    2\cos\frac{j\pi}{2(l+1)},\qquad 1\le j\le l,
~~~

by the sine eigenvectors of the path. The mean run length is $|S_{n-1}|/(s-|S_{n-1}|)$. This calculation explains the one-dimensional cosine factor, while (4) handles interacting directions over several steps.

To state the limiting restriction precisely, take **any** sequence of caps $B\to\infty$ and eligible graphs with widths $n\ge N_B$ so large that $\epsilon_B(n)\le(1+\ln B)^{-2}$. Assume $D_0\to0$ and choose witnesses as in (1). Then $H\to0$ and $d\to\infty$, since only finitely many polynomials of bounded degree and measure occur. Uniformly for $1\le m\le d$,

~~~math
            h_m/s=(1+o(1))(1-D_0)^m .
~~~

Indeed $m\epsilon_B(n)\to0$ by the degree bound. For any $m\to\infty$ in this range, (1) and (3) give

~~~math
       \frac1m\ln\|M^m\|_{2\to2}\longrightarrow\ln2,\qquad
       \frac{Z_m}{m}\longrightarrow0\quad\text{in probability}.
~~~

For the second assertion, at $u=\eta m$ with $\eta>0$ fixed, the exponents in (3) are negative of order $m$, and $\ln(s/a)=mH+o(1)=o(m)$. Thus the almost maximal norm occurs together with subexponential size for almost all positive singular values, even if the rank fraction tends to zero.

If also $mD_0\to0$, then $h_m/s\to1$, $`\|M^m\|_{2\to2}/2^m\to1`$ and

~~~math
            \boxed{\displaystyle
               Z_m/\sqrt m\ \Longrightarrow\ N(0,\pi^2/12).}
~~~

This follows directly from (2) since $s/a\to1$. In this limit one may include the zero singular values by assigning their logarithms the value $-\infty$. For another time scale, if $mD_0\to t\in(0,\infty)$, then the rank fraction tends to $e^{-t}$. These time scales are available since [the degree bound (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) gives $\ln d\gg H^{-1/3}\ln(1/H)$ for small $H$. Hence $dD_0\to\infty$ by (1) and $d\epsilon_B(n)\to0$.

If there is no uniform positive gap, the [one-step limit (6)](the-last-binary-step-that-can-return.md#a-criterion-using-just-the-vertices-of-outdegree-zero) supplies graphs with $D_0\to0$ at arbitrarily large widths for suitable increasing caps, so the width requirement above can be met. The spectral restrictions are necessary for such a sequence. They do not exclude it or prove a uniform lower bound on $D_0$.
