# Using several near periods in one random power

The [single grid estimate](../2026-12-19/the-critical-pressure-from-a-moving-gaussian-covariance.md#the-grid-test) uses an exponent with one random coordinate. We choose **one exponent with many independent coordinates**. Each coordinate can have logarithmic precision much smaller than $\ln(1/H)$, where $H$ is the log Mahler measure. Their logarithmic precisions add if the displacements of the contracting roots in the different coordinates are sufficiently independent.

The result gives a positive fraction of the full entropy at $\lambda nH/\ln(1/H)$ draws under an angular hypothesis. We give an explicit family of angular configurations satisfying this hypothesis where both the [individual grid and projection tests](the-walk-at-one-over-the-logarithm-of-the-sparse-rate.md#the-sample-size) are inconclusive, even on subsets of comparable mass. We also improve the transfer from a list of independent random powers to the ordinary walk by integrating an entropy derivative.

## Several simultaneous near periods

Let $\mathcal Z$ be a finite nonempty conjugation-invariant set of points $`z=e^{-h_z+2\pi\mathrm i\theta_z}`$ in the punctured open unit disk. Put $`h=\sum_z h_z\to0`$ and $`b_z=h_z/h`$. Use the real Euclidean space of conjugation-compatible vectors in $\mathbb C^{\mathcal Z}$ with the usual norm. Its dimension is $`D=|\mathcal Z|`$. Write $`v_j=(\sqrt{b_z} e^{2\pi\mathrm i j\theta_z})_z`$ for integers $j$.

Fix constants $a>0$, $A\ge1$. Suppose there is an integer $N\ge1$ such that

~~~math
    N\max_z h_z=o(1),\qquad
      \frac1N\sum_{j=0}^{N-1}v_jv_j^*\succeq a\,\mathrm{diag}(b_z).
                                                                        \tag{1}
~~~

For instance the matrix inequality is an equality with $a=1$ for distinct angles on the grid of denominator $N$. The same lower bound holds on every translated interval of $N$ indices by unitary conjugation.

Suppose there are $r\ge1$ positive integers $`m_i`$, a number $\beta\to0$ and complex entries $`c_{zi}`$, compatible with conjugation, such that, writing $B=\ln(1/\beta)$,

~~~math
 \begin{gathered}
        z^{m_i}=\exp(-\beta c_{zi}),\qquad
        |c_{zi}|\le A,\qquad \ln(2r)=o(B),
        \\ \sum_{i=1}^r |c_{zi}|^2\ge ar\quad(z\in\mathcal Z),
       \qquad
        \sum_z b_z\left|\sum_{i=1}^r c_{zi} u_i\right|^2
                        \le A^2\|u\|^2\quad(u\in\mathbb R^r).
 \end{gathered}                                                        \tag{2}
~~~

**Independent exponent theorem.** Fix $`0<\epsilon<1/2`$. For all sufficiently late configurations and all sufficiently large widths $w$ at the given configuration, there exist independent random integers $`J_1,\ldots,J_l`$ in $[0,w)$, with

~~~math
   \boxed{\begin{aligned}
     l&\le \frac{C w h}{\epsilon rB},
     \\ -\ln\max_y\Pr\left\{\left(\sum_{i=1}^l z^{J_i}\right)_{z\in\mathcal Z}
                          =y\right\}
                    &\ge (1-\epsilon)wh .
   \end{aligned}}                                                      \tag{3}
~~~

Here and below $C$ depends only on $a,A$. The exponent laws need not be identical. They can be chosen to give the same peak bound with any prescribed signs in front of the powers.

**Consequence for the ordinary walk.** Let $\alpha$ be a nontorsion algebraic unit with $H=\ln M(\alpha)\to0$ and $L=\ln(1/H)$. Use a set of its contracting conjugates satisfying (1)–(2). Let $`f_n(t)`$ be the entropy in nats of the reading on $1,\ldots,\alpha^{n-1}$ with independent Poisson digits of mean $t$. At all sufficiently late units, for every width $n$ and $t\ge0$,

~~~math
     \boxed{\displaystyle
     \frac{f_n(t)}{nh}\ \ge
           (1-\epsilon)\left(1-\exp\left(-\frac{\epsilon rB t}{C h}\right)\right).}
                                                                         \tag{4}
~~~

For both fixed-count conclusions assume $d\ln(6n)=o(nH)$, where $d=\deg\alpha$. If $h\gg H$ and $rB\gg L$ then at $k\sim\lambda nH/L$ for every fixed $\lambda>0$ the entropy of the sum of $k$ uniform powers is $`\gg_\lambda nH`$. The constants may also depend on $a,A$ and the two comparison constants. If $h\sim H$ and $rB\gg L$, the entropy is $(1+o(1))nH$ whenever $nH/L=o(k)$ and $k=O(nH)$. Both conclusions apply with or without replacement, also on reduction at any $n$-bit prime. The same conclusions hold using inverses of expanding conjugates by reversing the word.

## Choosing a block of exponents

Put

~~~math
   D(t)=\mathrm{diag}(e^{-2 h_z t}),\qquad D(0)=I,\qquad
                    \ln\det D(t)=-2ht .
~~~

In the proof of (3) $t$ denotes the position along the word. The coordinates of an exponent $j$ will be

~~~math
                 \beta^{-1}D(j)^{1/2}v_j
                     =\big(\beta^{-1}\sqrt{b_z}\,z^j\big)_z .
~~~

Fix $t\ge0$ and a positive definite comparison covariance $V\succeq D(t)$. Define

~~~math
       \rho=\mathop{\mathrm{tr}}\big(V^{-1}D(t)\mathrm{diag}(b_z)\big)
                    \in[0,1].
~~~

We construct a random exponent whenever $\rho\ge\epsilon/3$.

For $j$ in the $N$ integers beginning at $\lceil t\rceil$, let $`U_j`$ have $r$ columns with entries

~~~math
                 (U_j)_{zi}=e^{-h_z j}(v_j)_z c_{zi}.
~~~

The norm of $`V^{-1/2}U_j`$ is at most $A$ by (2) and $`\|V^{-1/2}D(j)^{1/2}\|\le1`$. If we replace $D(j)^{1/2}$ by $D(t)^{1/2}$ in these columns, the change after whitening has Hilbert–Schmidt norm at most $`A\sqrt r N\max h_z=o(\sqrt r)`$. For the modified matrix, (1) conjugated by each diagonal matrix of $`c_{zi}`$ and summed over $i$ shows that the mean over $j$ of the squared whitened Hilbert–Schmidt norm is at least

~~~math
          a\sum_z (V^{-1})_{zz} e^{-2 h_z t} b_z
                         \sum_i |c_{zi}|^2
                    \ge a^2 r\rho .
~~~

Equivalently take the trace in complexified coordinates, which has the same value as the real trace. Thus some $`U=U_j`$ has

~~~math
              \mathop{\mathrm{tr}}(U^*V^{-1}U)\ge a^2 r\epsilon/6 .
                                                                         \tag{5}
~~~

Take $R=\beta^{-1/4}$, independent uniforms $`X_i`$ on $[0,1]$ and $`q_i=\lfloor R X_i\rfloor`$. Use the random exponent

~~~math
                  J=j+\sum_i m_i q_i .
~~~

With either sign, the difference $Y$ between its signed coordinate vector and the signed vector at the deterministic base $j$ is

~~~math
        Y=\pm\left(\beta^{-1}e^{-h_z j}(v_j)_z
                      \left[\exp\left(-\beta\sum_i c_{zi} q_i\right)-1\right]\right)_z
                 =\mp R U X+E_0.
~~~

We claim there is a deterministic positive semidefinite matrix $E$ with

~~~math
     E_0E_0^*\preceq E,\quad
     \ln\frac{\det(V+E)}{\det V}=O_A(r\ln(2r)),\qquad
     \mathop{\mathrm{tr}} E=O_A(r^2+1).
                                                                         \tag{6}
~~~

For the linear rounding error the matrix $`2rUU^*`$ suffices, reserving a factor of two for the nonlinear term. For degree $k\ge2$ use $r^k$ vectors indexed by ordered $k$-tuples of indices, with entries

~~~math
             \frac{\beta^{k-1}R^k}{k!}
                 e^{-h_z j}(v_j)_z c_{zi_1}\cdots c_{zi_k}.
~~~

Denote them by $`b_{k,I}`$. Their scalar coefficients have absolute value at most one, and their norms both before and after whitening are at most $\beta^{k-1}(RA)^k/k!$. Add to $`2rUU^*`$ the matrix

~~~math
                    \sum_{k\ge2} 2^k r^k\sum_I b_{k,I} b_{k,I}^* .
~~~

Weighted Cauchy–Schwarz proves the first inequality of (6) since $`\sum_{k\ge2}2^{-k}=1/2`$. The added matrix has trace at most

~~~math
             \beta^{-2}\sum_{k\ge2}\frac{(2r^2 A^2\beta^{3/2})^k}{(k!)^2}
                        =O_A(\beta r^4)=o(1)
~~~

in either metric by (2). The linear matrix has rank at most $r$ and whitened norm at most $2rA^2$, and adding the nonlinear matrix increases log determinant by at most its whitened trace. This proves (6).

## Determinant and density

For $`\varphi_V`$ the centered Gaussian density of covariance $V$, use the update $`W=E+R^2UU^*`$. We have

~~~math
 \begin{aligned}
        \mathbb E\varphi_V(y-Y)
               &\le e^{C r\ln(2r)}\varphi_{V+W}(y),
        \\ \ln\det(V+W)-\ln\det V&\ge c\,\epsilon rB .
 \end{aligned}                                                        \tag{7}
~~~

For the density use (6) to absorb $`E_0`$. Specifically

~~~math
      \varphi_V(x-E_0)
         \le e^{1/2}\left(\frac{\det(V+E)}{\det V}\right)^{1/2}
                                  \varphi_{V+E}(x)
~~~

because splitting $`x=(x-E_0)+E_0`$ gives $`x^*(V+E)^{-1}x\le(x-E_0)^*V^{-1}(x-E_0)+1`$. Now the density of $X$ on the cube is bounded by a constant to the power $r$ times the standard Gaussian density. Integration proves the first bound of (7). For the second, the eigenvalues $`\lambda_i`$ of $`U^*V^{-1}U`$ lie in $[0,A^2]$. By concavity and (5),

~~~math
       \sum_i \ln(1+R^2\lambda_i)
          \ge \ln(1+R^2 A^2)\sum_i\lambda_i/A^2
          \ge c\,\epsilon rB .
~~~

The determinant lemma proves (7).

Use the [backwards covariance schedule](../2026-12-19/the-critical-pressure-from-a-moving-gaussian-covariance.md#moving-the-covariance) with a time horizon $`T=w-N-\lceil R\sum_i m_i\rceil-2`$. Take $w$ arbitrarily large at each fixed configuration. Start with $V=D(T)$ and move $t$ backwards from $T$ to zero, maintaining $V=D(t)+\sum W$ over updates performed. When $\rho\ge\epsilon/3$, perform (7), repeating at that time as needed. Otherwise move until the threshold or the endpoint. The schedule uses deterministic choices of $j$ and of covariances before taking any random variables. The horizon ensures $`0\le J<w`$.

With $l$ updates so far, (6)–(7) and the trace bound for the determinant give

~~~math
          c\,\epsilon rB l
           \le 2hT+\ln\det V
           \le 2hT+D\ln(1+C_A l(r^2+rR^2+1)/D).
~~~

Here $`\|U\|\le A`$ by (2). The inequality first proves termination and $l=O(w)$ at a fixed configuration. The last term is then $`o_w(w)`$, giving the first bound of (3).

Start the random sum with an independent Gaussian of covariance $D(T)$. Every update costs a multiplicative factor at most $e^{C r\ln(2r)}$ in the density comparison with the current Gaussian. During continuous motion the comparison factor is at most the square root of the determinant ratio, by monotonicity in the quadratic form. The increase of log determinant per unit of backward time there is $2h\rho\le 2h\epsilon/3$. At the end $V\succeq I$. An atom of size $p$ of the sum of the $Y$ variables gives density at least $`p\varphi_{D(T)}(0)`$ at its location. Hence

~~~math
                -\ln p\ge hT(1-\epsilon/3)-Cl r\ln(2r).
~~~

The last term divided by $wh$ is $O(\ln(2r)/(\epsilon B))=o(1)$ for fixed $\epsilon$. The deterministic offsets and common invertible rescaling do not affect peak probabilities. This proves (3).

## Integrating the entropy gain from Poisson digits

This transfer works for any construction of independent powers with the bounds in (3). For a word of $u$ powers at the unit, let $`P_u(t)`$ be the Poisson reading law and $`D_j(t)`$ its divergence after translation by $\alpha^j$ against its original law. The [Poisson differentiation identity](a-square-bound-for-matching-two-separated-powers.md#separating-two-sites) is

~~~math
               f_u'(t)=\sum_{j=0}^{u-1}D_j(t)\qquad(t>0).
~~~

Fix an integer $q\ge2$, use $u=qw$, and in each of the first $q-1$ blocks of length $w$ place an independent copy of the walk from (3), with positive signs. At the unit, equality implies equality at all selected evaluations, so each block has entropy at least $(1-\epsilon)wh$. Their combined sum $Y$ has entropy at least

~~~math
                  (q-1)(1-\epsilon)wh-O_q(d\ln(2+l)).
~~~

Indeed the [entropy cost of a cut](localization-of-the-posterior-for-ordinary-powers.md#the-cost-in-entropy-of-a-cut) applies since all words have at most $(q-1)l$ terms. After division by the power at a cut any difference of partial readings over the same total is an algebraic integer of modulus at most $2(q-1)l$ in every embedding, using the appropriate side of the cut.

Add this walk to the independent Poisson reading, translating all exponents by $s$ fixed in $[0,w)$. The entropy of the result is at least $\mathsf H(Y)$. Each independent step with exponent $J$ before translation costs at most $`\mathbb E D_{J+s}(t)`$ in information gain, by taking the original Poisson law as reference in the mean divergence and dropping prior independent noise. Average over $s$. For a fixed $s$, $J+s$ stays inside $[0,qw)$, and the expected number of occurrences of each site is at most $l$ in the full sum over steps and shifts. Indeed for each slot in the $l$-step list the $q-1$ copies have the same exponent distribution shifted by multiples of $w$, so their probabilities summed over the shifts are at most one per site. Consequently

~~~math
       (q-1)(1-\epsilon)wh-O_q(d\ln(2+l))
               \le f_{qw}(t)+\frac{C h}{\epsilon rB}f_{qw}'(t).
~~~

Multiply by the integrating factor $\exp(t\epsilon rB/(C h))$ and integrate from zero, using $`f_{qw}(0)=0`$ and continuity there by the digit entropy bound. After division by $qw$, let $w\to\infty$ at the fixed unit. The normalized entropy converges to its infimum by subadditivity in width. Let $q$ increase to prove (4) at every width.

For the two fixed-count claims, take $t=k/n$ in (4). Passing from Poisson digits to sampling with or without replacement costs $o(nH)$ by the [coupling at the sparse scale](the-walk-at-one-over-the-logarithm-of-the-sparse-rate.md#passing-to-poisson-digits). The same argument through $k=O(nH)$ uses $nt^2\ln(2/t)=o(nH)$ and $\sqrt{nH}\ln(2n)=o(nH)$, the latter by the degree bound cited there. When $kL/(nH)\to\infty$ and $rB\gg L$, let $\epsilon$ decrease to zero after applying (4) and use the [embedding upper bound](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget). A nonzero difference at the unit has norm of absolute value at most $e^{nH}(2k)^d$, below every $n$-bit prime eventually. Thus reduction preserves all these fixed-count statements.

## An angular family outside the two tests

The following example concerns arbitrary points of the disk. No assertion is made that these configurations occur as conjugates of algebraic units.

For growing $r$, take $r$ distinct odd primes $`q_i`$ in $[Q,2Q]$ with $r/8\le\ln Q\le r/3$. Such an interval exists elementarily. For $X=2\lfloor e^{r/3}/2\rfloor$, the central binomial coefficient is at least $2^X/(X+1)$ and each prime power dividing it is at most $X$ by the floor formula for factorial valuations. There are thus $\gg X/\ln X$ primes up to $X$. Remove those up to $\sqrt X$ and partition the remainder dyadically.

Take $`N=\prod_i q_i`$, $h=1/N$. Use $2^r$ points of equal mass $`h_z=h/2^r`$ with angles

~~~math
                    \theta_\delta=\sum_{i=1}^r\delta_i/q_i\bmod1 ,
                     \qquad \delta_i\in\{-1,1\}.
~~~

They are distinct by reduction modulo each $`q_i`$ after multiplication by $N$. For $`m_i\in[1,N)`$ choose the integer equal to one modulo $`q_i`$ and zero modulo the other primes. Then with $\beta=1/Q$,

~~~math
           c_{\delta i}=Q m_i h_z-2\pi\mathrm i\,Q\delta_i/q_i .
~~~

The real part is at most $Q/2^r$ and the imaginary part has absolute value between $\pi$ and $2\pi$. Averaging over signs gives the norm bound in (2) with an absolute constant, since $r(Q/2^r)^2=o(1)$. Thus (1) and (2) hold, with $rB\sim\ln(1/h)$ and $B=o(\ln(1/h))$.

First, no subset of mass $\gg h$ passes the individual grid test with parameter at most $h^c$ for fixed $c>0$. If $m$ is a prospective grid denominator then all selected angles must satisfy $`\|m\theta_\delta\|_{\mathbb R/\mathbb Z}\ll h^c`$. Given a fixed positive integer $s$, if at least $s$ primes do not divide $m$, fix all signs except those at $s$ such primes. The resulting angles multiplied by $m$ have spacing at least $(2Q)^{-s}$ by the same reduction argument. Thus at most a $2^{-s}$ fraction of the full set satisfies the requirement. For a fixed positive mass fraction choose $s$ large enough to exclude this. Hence $m\ge N/(2Q)^s$. Its product with even a single occupied mass is at least $1/(2^r(2Q)^s)=h^{o(1)}$, too large for the grid test.

Second, for every conjugation-invariant selection of comparable mass, the normalized projection column $v$ of the [one-digit test](the-walk-at-one-over-the-logarithm-of-the-sparse-rate.md#a-statistic-for-one-new-digit) has at least $h^{-1+o(1)}$ positive-index entries exceeding $1/2$. In fact put $`w_j=(e^{2\pi\mathrm i j\theta_\delta})_\delta`$ on the selection, $`a_0=h/2^r`$ and $`G=\sum_{j\ge0}e^{-2a_0 j} w_j w_j^*`$. By splitting into periods and using orthogonality,

~~~math
             G=\frac{N}{1-e^{-2a_0N}}(I+E),
                      \qquad \|E\|\le 2a_0 N.
~~~

The projection formula gives

~~~math
         v_j=e^{-a_0j}
              \frac{w_j^*G^{-1}w_0}{w_0^*G^{-1}w_0}.
~~~

It is real by conjugation. For $`1\le j<N`$ with $`\|j/q_i\|_{\mathbb R/\mathbb Z}\le1/(100r)`$ for all $i$, every component of $`w_j`$ has real part at least $\cos(2\pi/100)$. This gives $`v_j>1/2`$ for large $r$. By the Chinese remainder theorem there are at least $N(100r)^{-r}-1=h^{-1+o(1)}$ such indices. Even after removing $h^{-1+c-o(1)}$ indices, for every fixed $\tau>0$ the weighted exponential sum

~~~math
                   h\sum_{\text{remaining }j\ge1}v_j^2
                             \exp(\tau\ln(1/h)(v_j)_+)
~~~

diverges. Thus the flexible projection criterion also misses this example.

This explains a gain from using several near periods of the **same** points in the same exponent. The argument leaves open whether every family of small units has enough mass in configurations controlled by these methods, or whether the sparse entropy has a uniform positive fraction in general. Even a general positive fraction at this scale would still require a further step for a uniform lower bound on log Mahler measure.
