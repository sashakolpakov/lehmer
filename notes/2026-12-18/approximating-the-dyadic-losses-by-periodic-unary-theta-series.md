# Approximating the dyadic losses by periodic unary theta series

The theta series of the actual score losses admits weight-one-half modular approximations from finite prefixes. Their uniform error at period $Q$ is asymptotic to $\sqrt\pi(a_0-h)/Q$, where $h$ is the infimum of the log Mahler measures. A first drop below the degree-ten benchmark occurs exactly when one of these approximations exceeds an explicit error at a single point.

For the minimal polynomials $P$ of nontorsion algebraic units, put $`G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1`$. Root powering retains multiplicities and the norm sums absolute coefficients. Write $m_j=64\cdot2^j$, $a_j=(\ln G_{m_j})/m_j$, and $\mu_j=a_j-a_{j+1}$. The score comparisons give $a_j\downarrow h$. Set $c_0=\mu_0$ and $c_j=c_{-j}=\mu_j/2$ for $j\ge1$. Their total mass is $M=a_0-h$. For $z$ in the upper half-plane and $q=e^{2\pi iz}$ the series $\Theta(z)=\sum_{j\in\mathbb Z}c_j q^{j^2}$ is bounded by $M$. [Dyadic scores and benchmark persistence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## A finite modular approximation

For each integer $Q\ge2$ define

~~~math
  M_Q=\sum_{|j|\lt Q/2}c_j,\qquad
  \Theta_Q(z)=\sum_{|j|\lt Q/2}c_j
                       \sum_{k\in\mathbb Z}q^{(j+kQ)^2}.
~~~

The inner theta series are holomorphic modular forms of weight $1/2$ on $\Gamma_1(4Q^2)$ with the classical theta multiplier. To see the level, write $g=\gcd(j,Q)$ and $b=Q/g$. After dividing the summation variable by $g$, expand the residue class $j/g$ on the units modulo $b$ by Dirichlet characters. Odd characters cancel on summing over both signs. For an even character induced by a primitive character of conductor $f\mid b$, remove the excluded prime divisors of $b$ by inclusion-exclusion. This gives primitive unary theta series with square dilations $(ge)^2$, where $e$ divides the product of the primes dividing $b$ and coprime to $f$. Each $gef$ divides $Q$, so each term has level dividing $4Q^2$ and its character restricts to the trivial one on $\Gamma_1(4Q^2)$. The zero class gives the ordinary theta series at $Q^2 z$. [Serre and Stark, *Modular forms of weight 1/2*](https://doi.org/10.1007/BFb0065296)

With $z=(x+it)/(2\pi)$ put $`E_Q=\sup_{x\in\mathbb R,\ t>0}\sqrt t\,|\Theta_Q(z)-\Theta(z)|`$. Then

~~~math
 \sqrt\pi\,M_Q\ \le\ Q E_Q
    \ \le\sqrt\pi\,M_Q+\sqrt{2/e}\,(M-M_Q).                         \tag{1}
~~~

At $x=0$, Poisson summation gives $\sqrt t\sum_k e^{-t(j+kQ)^2}\longrightarrow\sqrt\pi/Q$ as $t\downarrow0$. The bounded target contributes zero in this limit, giving the lower bound. For a retained $j$ the extra terms have $|j+kQ|\ge Q(|k|-1/2)$ for $k\ne0$. Hence, with $v=tQ^2$,

~~~math
 Q\sqrt t\sum_{k\ne0}e^{-t(j+kQ)^2}
   \le\sqrt v\sum_{k\in\mathbb Z}e^{-v(k+1/2)^2}
   =\sqrt\pi\left(1+2\sum_{\ell\ge1}(-1)^\ell e^{-\pi^2\ell^2/v}\right)
   \le\sqrt\pi .
~~~

The equality is Poisson summation and the last sum is alternating with decreasing magnitudes. An omitted $j$ contributes at most $`\sup_{t>0}\sqrt t\,e^{-tj^2}=1/(|j|\sqrt{2e})\le\sqrt{2/e}/Q`$ per unit of mass. These estimates hold for every real $x$ by the triangle inequality, proving (1).

Since $M_Q\to M$, it follows that $Q E_Q\to\sqrt\pi(a_0-h)$. In particular a strict upper bound below $\sqrt\pi a_0$ along any unbounded sequence of $Q$ would give $h>0$. The rate $O(1/Q)$ by itself holds for every nonnegative summable sequence of losses.

Let $\tau$ be the Mahler measure of the degree-ten Lehmer polynomial. A first drop occurs if and only if $h<\ln\tau$. By (1), persistence gives $Q E_Q\le\sqrt\pi(a_0-\ln\tau)$ for every $Q$. After any first drop the limit is strictly larger. Consequently a first drop occurs precisely when there exist $Q$, $x$, and $t>0$ such that

~~~math
      Q\sqrt t\,|\Theta_Q((x+it)/(2\pi))-\Theta((x+it)/(2\pi))|
          >\sqrt\pi(a_0-\ln\tau).
~~~

One can even take $x=0$, since the lower bound in (1) already converges to the same limit. Determining which side of the threshold the actual minima occupy remains open.

## The rate for arbitrary periodic coefficients

There is also a formula at one prescribed height per period. Fix any $v>0$ and take $z_Q=iv/(2\pi Q^2)$. Then

~~~math
 \lim_{Q\to\infty}\big(\Theta_Q(z_Q)-\Theta(z_Q)\big)
       =(a_0-h)\,2\sum_{k\ge1} e^{-vk^2}.
~~~

For each retained $j$, the copies with $k\ne0$ contribute $\sum_{k\ne0}e^{-v(k+j/Q)^2}$ per unit of mass. At each fixed $j$ this converges to $2\sum_{k\ge1}e^{-vk^2}$, and it is bounded by $\sum_{k\ne0}e^{-v(|k|-1/2)^2}$ for all retained $j$. The omitted part of the target is at most $M-M_Q$. Dominated convergence gives the formula. Thus one may use $v=1$ throughout and compare the limit to the same explicit Gaussian sum times $a_0-\ln\tau$.

Every model $F(z)=\sum_{n\in\mathbb Z}b(n)q^{n^2}$ with $Q$-periodic complex coefficients and finite error $`E(F)=\sup_{x,t}\sqrt t\,|F(z)-\Theta(z)|`$ has $`Q E(F)\ge\sqrt\pi\,\mu_0`$. Indeed the limit at infinity forces $b(0)=c_0$. Average the translates by $r/Q^2$ in $z$ for $0\le r<Q^2$. This retains exactly the terms with $Q\mid n$ in each series and contracts the error norm. The projected modular model is $b(0)\sum_{k\in\mathbb Z}q^{Q^2k^2}$, while the projected target is bounded by $M$. Taking the limit at the zero cusp gives the stated lower bound. Root squaring gives $\mu_0\ge d_0\ln2/(2m_0)>0$ for a winning degree $d_0$. Thus even optimizing all the $Q$-periodic coefficients leaves an error of order at least $1/Q$.

The height weight matters. For every $0<\beta<1/2$, the full-half-plane supremum of $t^\beta|F-\Theta|$ is infinite for every such periodic model. Finiteness would again force $b(0)=\mu_0$ at infinity. At zero the projected model then grows like $\mu_0\sqrt\pi/(Q\sqrt t)$ while the projected target stays bounded. This applies in particular to the usual weight-$`1/2`$ factor $t^{1/4}$.
