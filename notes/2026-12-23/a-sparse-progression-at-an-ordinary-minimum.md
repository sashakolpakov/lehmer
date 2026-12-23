# A sparse progression at an ordinary minimum

## Keeping the linear term on every prefix

Let $p$ have $n^3$ bits and $x$ have order at least $n^3$ modulo $p$. Suppose this pair minimizes the number of distinct ordinary binary sums on $[0,n)$ among all such inputs. For $I\subseteq[0,n)$ and an integer $b\ge1$ write

~~~math
     A_I(b)=\left\{\sum_{i\in I}u_i x^i\bmod p:
                           u_i\in\{0,\ldots,b\}\right\},\qquad
     S=\ln |A_{[0,n)}(1)|,\qquad s=S/n .
~~~

Take $n$ sufficiently large and $s$ sufficiently small. Let $P$ be the minimal polynomial of a [winning unit](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units) marked at $x$, and put $H=\ln M(P)$ for its log Mahler measure. Thus $0\lt H\le s$. The result holds also for the minimizing unit itself.

**Theorem.** For every real $1\le V\le n/8$ there is a power of two $L$ with $V\le LH\lt2V$, an integer $a=\lceil 2\pi\exp(LH)\rceil$ and a single mask $J\subseteq[0,n)$ satisfying

~~~math
 \boxed{\begin{aligned}
     |J|&=\lceil n/L\rceil\le nH/V+1,\qquad \ln(a+1)\le2V+3,
     \\ \ln |A_{J\cap[0,v)}(a)|&\ge LH\,|J\cap[0,v)|\ge vH
                                     \qquad(0\le v\le n).
 \end{aligned}}                                                       \tag{1}
~~~

Here $v$ is integral. The mask consists of initial pieces of arithmetic progressions of a common stride. At the full length its alphabet has at most $`3|J|+2V`$ excess log capacity over $nH$, since $\ln(a+1)\le LH+3$ and $`L|J|\lt n+L`$.

In particular for $0\lt\eta\le1$ take $V=s^{-\eta}$. This lies in range eventually since the zero and the $n$ individual powers give $S\ge\ln(n+1)$. Then

~~~math
       |J|\le s^\eta S+1,\qquad
       \ln(a+1)\le 2s^{-\eta}+3,\qquad
       S-\ln |A_J(a)|\le S-nH.                                    \tag{2}
~~~

The residual $S-nH$ uses the actual marked irreducible polynomial. The estimate does not assert that this residual is summable after normalization.

## Choosing the progression and counting its sums

Take a root $\alpha$ of $P$. For each power of two $q$ let $`e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]`$. As in the [dyadic stride construction (6)](../2026-12-20/near-injectivity-on-unions-of-stride-classes.md#a-partition-and-an-upper-bound-for-this-construction), $`e_{2q}/e_q`$ is one or two by the tower law, since $\alpha^q$ satisfies a quadratic over $\mathbb Q(\alpha^{2q})$. Thus $`q/e_q`$ starts at one and either stays unchanged or doubles. It is unbounded because $`e_q\le\deg P`$. Choose the first $q$ with $`(q/e_q)H\ge V`$, and set $`e=e_q`$, $L=q/e$ and $\beta=\alpha^q$. Then $V\le LH\lt2V$. Each conjugate of $\beta$ is obtained exactly $e$ times on raising the conjugates of $\alpha$ to the $`q`$th power. Consequently $\ln M(\beta)=LH$.

In increasing order list all sites $qt+i$ for $t\ge0$ and $0\le i\lt e$. The number below $v$ is

~~~math
               e\lfloor v/q\rfloor+\min(e,v\bmod q)\ge v/L .
~~~

Keep the first $\lceil n/L\rceil$ sites in this list. They all lie below $n$, and truncation still leaves at least $\lceil v/L\rceil$ sites below every $v\le n$. This also handles strides larger than the original word.

For each $i$ the chosen sites below $v$ give $`m_i`$ consecutive powers of $\beta$ starting at exponent zero, multiplied by $\alpha^i$. The factors $1,\alpha,\ldots,\alpha^{e-1}$ form a basis over $\mathbb Q(\beta)$, so the separate counts multiply. Since $a+1>2\pi M(\beta)$, the [all-length digit bound (1)](../2026-12-21/covering-the-whole-relation-lattice-at-every-fixed-algebraic-unit.md) gives at least $`M(\beta)^{m_i}`$ distinct values on each progression, also valid for $`m_i=0`$. Multiplying proves (1) in the number field.

## Transfer of the enlarged alphabet

For clarity, the [ordinary minimum transfer](the-relative-drops-carried-by-two-ordinary-readings.md#finding-a-short-interval-with-little-decrease) allows a marked factor of a binary collision. Its degree $d$ is below $n$, and the [native comparison (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives $H\le s$ since the fitted gcd contains $P$. For any difference polynomial $F$ of two words of length $n$ with digits at most $\exp(n)$, if $F(\alpha)\ne0$ then

~~~math
       \ln |N_{\mathbb Q(\alpha)/\mathbb Q} F(\alpha)|
          \le d(\ln n+n)+nH\lt\ln p .
~~~

Indeed at each embedding bound the value by $n\exp(n)$ times the larger of one and the $`n`$th power of the modulus of the conjugate. Vanishing at $x$ would force the nonzero integer norm to be divisible by $p$, since $P(x)=0$ modulo $p$. Conversely vanishing at $\alpha$ implies vanishing at $x$ by monic division. The chosen $a$ is below $\exp(n)$, so this preserves all counts in (1), completing the proof.
