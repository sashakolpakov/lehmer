# An Abelian and Tauberian test on a positive series of Gaussian drops

There is an exact positive measure whose total mass we can compute and whose lower tail tests ordinary subset-sum growth. It comes from the successive ratios of a theta sum at the original prime. A fixed fraction of the measure must occur at indices of order at most the bit length. We prove the equivalence and leave the lower bound on that fraction open.

## The inequality to prove

Choose an odd $n$-bit prime $p$, a multiplier $x$ of order at least $n$ modulo $p$, and a monic polynomial $Q\in\mathbb Z[X]$ of degree $d\ge1$ with constant coefficient $\pm1$ and $Q(x)=0\bmod p$. We may require every coefficient to have absolute value at most $2^{d+1}$.

Take all real sequences satisfying the recurrence $Q(S)y=0$, where $S$ is the forward shift, whose first $d$ values form a vector in

~~~math
            \mathbb Z^d+\frac1p(1,x,\ldots,x^{d-1})\mathbb Z .
~~~

Each initial vector gives exactly one sequence. Set, for $j\ge d$ and $k\ge1$,

~~~math
 \Theta_j=\sum_y e^{-\pi^2\sum_{l=0}^{j-1} y_l^2},
 \qquad
 c_k=\ln\frac{\Theta_{d+k-1}\Theta_{d+k+1}}{\Theta_{d+k}^2},
 \qquad D(z)=\sum_{k\ge1}c_k z^k .
~~~

All the $c_k$ are nonnegative. We will prove $D'(1)=\ln\Theta_d$, which is comparable to $\ln p$ for $d\le n/4$. Define the probability on positive integers

~~~math
                       \nu(k)=\frac{k c_k}{\ln\Theta_d}.
~~~

**Question.** Are there absolute $\delta,\eta>0$ and an integer $B\ge1$ such that for all sufficiently large $n$ and every such $p,x,Q$ with $d\le\delta n$,

~~~math
             \boxed{\displaystyle
                 \sum_{1\le k\le Bn} k c_k\ \ge\ \eta\ln\Theta_d\ ?}     \tag{1}
~~~

**Theorem.** This is equivalent to a uniform bound of the form $e^{c n}$, $c>0$, from below for the number of distinct sums of subsets of $1,x,\ldots,x^{n-1}$ in the prime cycle. Equivalently one can ask for an absolute positive lower bound for either of the two quantities

~~~math
            \frac{D'(e^{-1/n})}{D'(1)},\qquad
            \frac{n\big(D(1)-D(e^{-1/n})\big)}{D'(1)} .                \tag{2}
~~~

The constants, including $\delta$, may differ between these statements. There is also a finite expression for the left side of (1). For $m=Bn$ it is

~~~math
        \ln\frac{\Theta_d}{\Theta_{d+m}}
                 -m\ln\frac{\Theta_{d+m}}{\Theta_{d+m+1}}.             \tag{3}
~~~

This subtracts the last slope times the number of steps. Pure exponential decay of $\Theta$ throughout this interval would contribute zero.

## The first moment and the two directions of comparison

Write $g_k=\ln(\Theta_{d+k-1}/\Theta_{d+k})$. By the [two-sample identity (6)–(7)](a-single-real-recurrence-for-the-binary-collision-probability-at-a-prime.md#concavity-from-two-lattice-samples), $\Theta_j$ decreases to one, $g_k\ge0$, and $c_k=g_k-g_{k+1}\ge0$. In particular $g_k\to0$. For every integer $m\ge1$, summation of nonnegative terms gives

~~~math
 \begin{aligned}
      \sum_{k\ge1} k c_k&=\sum_{l\ge1}g_l=\ln\Theta_d,
      \\ \sum_{k\ge1}\min(k,m)c_k&=\sum_{l=1}^{m}g_l
                                 =\ln\frac{\Theta_d}{\Theta_{d+m}} .
 \end{aligned}                                                       \tag{4}
~~~

Subtract $m g_{m+1}$ in the second identity to get (3). At width $d$ Poisson summation and the zero term in the dual give $`\Theta_d\ge p\,\pi^{-d/2}`$. Conversely the Gaussian sum on each of the $p$ cosets of $\mathbb Z^d$ is maximized at the zero coset by Poisson summation. Thus

~~~math
       -d\ln\sum_{l\in\mathbb Z} e^{-\pi^2 l^2}
                       \le h_d=\ln(p/\Theta_d)\le d\ln\sqrt\pi.        \tag{5}
~~~

In particular $\ln\Theta_d=\ln p+O(d)$.

For $d\le n/4$ define the finite ratio

~~~math
           J=\frac{\ln(\Theta_d/\Theta_n)}{\ln\Theta_d}
             =\mathbb E_\nu\min\left(1,\frac{n-d}{k}\right).          \tag{6}
~~~

By (4), splitting at $Bn$ gives the quantitative Tauberian inequalities

~~~math
      \frac{3}{4B}\nu([1,Bn])\le J\le\nu([1,Bn])+\frac1B .           \tag{7}
~~~

The first expression in (2) is $\mathbb E_\nu e^{-(k-1)/n}$. It lies between $e^{-B}\nu([1,Bn])$ and $\nu([1,Bn])+e^{-B}$. The second expression is $\mathbb E_\nu[(1-e^{-k/n})/(k/n)]$, so lies between $(1-e^{-1})J$ and $4J/3$. Indeed $(1-e^{-1})\min(1,1/t)\le(1-e^{-t})/t\le\min(1,1/t)$ for $t>0$. These comparisons prove the equivalence of (1), (2) and a uniform positive lower bound for $J$.

## Why the comparison is uniform in the polynomial

Let $K_n$ be the negative logarithm of the probability of agreement of two independent uniform subsets. A positive lower bound for $K_n/n$ is equivalent to uniform exponential growth of the support. One direction is Cauchy–Schwarz. For the other one can use the [binary atom bound (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), which gives log support at most $96 K_n$.

For **every** admissible recurrence, the [one-sided comparison (2)](a-single-real-recurrence-for-the-binary-collision-probability-at-a-prime.md#the-theta-sum-at-the-original-prime) and (5) give

~~~math
                 K_n\le h_n+C d\le J\ln\Theta_d+C' d.                 \tag{8}
~~~

If $K_n\ge c n$ uniformly, choose $\delta\le1/4$ so that $C'\delta<c/2$. This gives $J\gg c$ since $\ln\Theta_d\ll n$. Choose a fixed $B$ large enough in (7) to obtain (1).

Conversely suppose $s=K_n/n\to0$ along a sequence of eligible inputs. The [single recurrence theorem (3)–(5)](a-single-real-recurrence-for-the-binary-collision-probability-at-a-prime.md#choosing-one-recurrence-from-an-early-width) at $N=n$ produces, at each input, one $Q$ with

~~~math
       d\ll\frac{K_n}{\ln(1/s)},\qquad
       h_n=K_n+O\left(K_n\sqrt{\frac{s}{\ln(1/s)}}\right).
~~~

This polynomial has log measure at most $\sqrt{s\ln(1/s)}$, so its coefficients have magnitude at most $2^{d+1}$ for small $s$ by the elementary symmetric functions. Hence it satisfies any fixed degree fraction eventually, even with the coefficient restriction. Equations (5) and (6) now give

~~~math
               J=\frac{K_n}{\ln p}
                         \left(1+O\left(\frac1{\ln(1/s)}\right)\right).
                                                                         \tag{9}
~~~

By (7), for this **same polynomial at every cutoff**,

~~~math
          \nu([1,Bn])\ll B s\qquad (B\ge1).                            \tag{10}
~~~

This contradicts (1) for any fixed $B,\eta>0$. In fact every $B=o(1/s)$ captures a vanishing fraction. This finishes the equivalence.

## A quantitative version using a single real argument

The unnormalized Abel expression has a useful one-sided approximation. For $m=n-d$, put

~~~math
       W=m\big(D(1)-D(e^{-1/m})\big)
         =\sum_{l\ge1} m(1-e^{-1/m})\,e^{-(l-1)/m}g_l .
~~~

The equality follows by summing the tails of $c_k$. From (4),

~~~math
       (1-e^{-1})\ln(\Theta_d/\Theta_n)
                  \le W\le \ln(\Theta_d/\Theta_n).
~~~

Thus for the $Q$ selected in (9), $W$ is between $(1-e^{-1}-o(1))K_n$ and $(1+o(1))K_n$. For every $Q$ with $d<n$, (8) gives $K_n\le W/(1-e^{-1})+C'd$.

For fixed $p,x,Q$, the Abel limit $\lim_{t\downarrow0}(D(1)-D(e^{-t}))/t=\ln\Theta_d$ follows from (4) by monotone convergence. The unresolved point is uniformity at $t=1/n$ as the prime and recurrence vary together. Neither positivity nor the value at the limit forces that uniformity.
