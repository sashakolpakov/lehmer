# Ordinary binary sums from two nonsingular blocks of centered residues

Let $g_0,\ldots,g_{n-1}$ be any list in the prime cycle $C_p$. Put

~~~math
          S=\ln\left|\left\{\sum_{i\in A}g_i:A\subseteq[0,n)\right\}\right|.
~~~

Choose $m$ residues $a_j$ and form $B_{ji}=[a_jg_i]_p$, with representatives in $(-p/2,p/2]$. All ranks and determinants below are taken **over the reals after centering**. The matrix modulo $p$ has rank at most one.

## Two square blocks

If there are two disjoint sets of $m$ columns, each giving a nonsingular square matrix, and on their union $I$ we have

~~~math
                 E_I=\frac1{p^2}\sum_{j=1}^m\sum_{i\in I}B_{ji}^2
                              \le\frac m4 ,
~~~

then

~~~math
       \boxed{\displaystyle S\ge m\left(\ln(80/33)-3/16\right)
                                       >m(\ln2+1/250).}                 \tag{1}
~~~

This uses just $2m$ positions. There is no assumption on the distribution of the other columns.

For powers $g_i=x^i$, take $a_j=a x^{j-1}$. Suppose $2m\le n$ and write $u_i=[ax^i]_p/p$ for $0\le i\le 3m-2$. It suffices that

~~~math
      \sum_{i=0}^{3m-2}u_i^2\le1/4,\qquad
      \det(u_{i+j})_{0\le i,j\lt m}\ne0,\qquad
      \det(u_{m+i+j})_{0\le i,j\lt m}\ne0.                                 \tag{2}
~~~

Indeed we use the first $2m$ columns. Every term occurs at most $m$ times in the two blocks together. The last $m-1$ powers in the test only supply character readings.

## Entropy on translates of the integer lattice

More generally let $I$ be the disjoint union of $b\ge1$ blocks of $t$ linearly independent columns each. For all $z>0$,

~~~math
   \boxed{\displaystyle
    S\ge t\ln\frac{4^b}{\binom{2b}b}-m\ln\Theta(z)-\frac z4 E_I,
       \qquad\Theta(z)=\sum_{r\in\mathbb Z}e^{-zr^2}.}                   \tag{3}
~~~

Take independent fair bits $\epsilon_i$ on $I$ and record

~~~math
         Y=\sum_{i\in I}\epsilon_i B_{\cdot i}\in\mathbb Z^m,
       \qquad Z=\sum_{i\in I}\epsilon_i g_i\in C_p .
~~~

For an independent copy $Y'$ the collision probability equals

~~~math
       \Pr(Y=Y')=\int_{(\mathbb R/\mathbb Z)^m}
                      \prod_{i\in I}\cos^2(\pi B_{\cdot i}\cdot y)\,dy .
~~~

Apply Hölder with exponent $b$ to the $b$ block products. In one block the $t$ arguments $B_{\cdot i}\cdot y$ in turns are jointly uniform. Indeed every nonzero integral combination of those columns is nonzero, so every nonconstant Fourier coefficient vanishes. Each integral before taking the $b$-th root therefore equals

~~~math
            \left(\int_0^1\cos^{2b}(\pi v)\,dv\right)^t
                          =\left(4^{-b}\binom{2b}b\right)^t .
~~~

Consequently the entropy $\mathsf H(Y)$ in nats is at least $t\ln(4^b/\binom{2b}b)$ by Jensen's inequality.

Given $Z$, the vector $Y/p$ lies in a single translate of $\mathbb Z^m$, because $Y_j\equiv a_j Z\bmod p$. On each such translate use Gaussian weights with the same center $\mu=\mathbb E(Y/p)$. The sum of weights is at most $\Theta(z)^m$. Indeed the one-dimensional periodization satisfies

~~~math
    \sum_{r\in\mathbb Z}e^{-z(r+c)^2}
       =\sqrt{\pi/z}\sum_{k\in\mathbb Z} e^{-\pi^2k^2/z}e^{2\pi\mathrm i k c}
       \le \Theta(z)
~~~

by computing its Fourier coefficients and evaluating at zero. Nonnegative relative entropy against the normalized weights on each translate now gives

~~~math
        \mathsf H(Y\mid Z)\le m\ln\Theta(z)
                      +z\mathbb E\|Y/p-\mu\|^2
                      =m\ln\Theta(z)+z E_I/4 .
~~~

The equality uses independence and variance $1/4$. Since $S\ge\mathsf H(Z)\ge\mathsf H(Y)-\mathsf H(Y\mid Z)$, this proves (3).

Take $t=m$, $b=2$ and $z=3$. We have $\Theta(3)\le1+2e^{-3}/(1-e^{-9})<11/10$ using $r^2\ge1+3(r-1)$ for $r\ge1$ and $e^3>20.08$. Also $\ln(40/33)> 2(v+v^3/3)>3/16+1/250$ for $v=7/73$. This proves (1).

## Real rank after deletions

For a second application suppose $n\ge4096m$, $m\ge1$, and

~~~math
          p^{-2}\sum_{j,i}B_{ji}^2\le n/64,\qquad
          \mathop{\mathrm{rank}}_{\mathbb R} B_J\ge m/2
                         \quad (|J|\ge n/2).
~~~

Then

~~~math
                            S>0.70m .                                  \tag{4}
~~~

In particular the [binary rank criterion](a-fixed-energy-test-from-the-rank-of-random-columns.md#a-question-in-the-prime-cycle) can use real rank, and this conclusion at the stated widths requires no limiting argument.

Take $t=\lceil m/2\rceil$ and $b=20$. Fewer than $0.495n$ columns have squared norm after division by $p$ greater than $1/(64\cdot0.495)$. Even after removing $20t$ columns more than half the original positions of norm squared at most this threshold remain. Hence we can successively choose $20$ disjoint independent $t$-sets from these positions. Formula (3) at $z=3$ gives

~~~math
           S>t\left(2.07-\frac{60}{4\cdot64\cdot0.495}\right)-0.096m
                    >0.70m.
~~~

Here $\binom{40}{20}=137846528820$, $\ln(4^{20}/\binom{40}{20})>2.07$ and $\ln(11/10)<0.096$. The two log bounds follow for instance by summing the first 20 terms of $\ln w=2\sum_{j\ge0}v^{2j+1}/(2j+1)$ at $v=(w-1)/(w+1)$ and bounding the tail by $2v^{41}/(41(1-v^2))$.

## What the first crossing would require

For an $n$-bit prime and $x$ of order at least $n$ take the powers as above. Let $D_h$ be the fraction of ordered pairs of disjoint $h$-sets of positions that give equal sums. Use the first $l$ with $4^lD_l\ge1$, if any.

If uniform exponential growth fails, there is a sequence with $l\to\infty$, $l=o(n)$ and $S\sim l\ln4$ by the [first-crossing theorem](the-first-size-at-which-disjoint-equal-sums-beat-four-to-the-minus-size.md#locating-the-first-crossing). Put $m=2l$. By (1) and (4), eventually on that sequence both of the following statements hold.

* Every frequency with squared norm at most $1/4$ on $3m-1$ consecutive powers starting at zero has a singular block in (2).
* Every matrix of $m$ readings of total squared norm at most $n/64$ after scaling has real rank below $m/2$ on some set of at least half the positions.

A single larger block also works. Taking $b=1$, $t=m$ in (3) gives $S>(\ln2-\ln(11/10)-3/16)m>0.40m$ for one nonsingular block of energy at most $m/4$. Thus at size $m=4l$ on the same sequence **every** frequency with $\sum_{i=0}^{2m-2}u_i^2\le1/4$ has singular leading Hankel matrix.

In particular it would suffice to obtain (2) at $m=2l$ at every sufficiently large eligible input with $l\le\delta n$ for one fixed $\delta>0$. This existence assertion remains open. A recurrence of order below $m$ on the window would force singularity, so control of squared norm alone does not supply the required ranks.
