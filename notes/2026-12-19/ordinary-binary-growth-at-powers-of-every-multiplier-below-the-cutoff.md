# Ordinary binary growth at powers of every multiplier below the cutoff

A small ordinary count gives a long interval on which **all subsets of positions** can be read at one algebraic unit with little loss. At a prime of $n$ bits we can use the first $kn$ positions once the log count on $n$ positions drops below $n(\ln 2)/k$. This gives an absolute exponential lower bound on $n$ positions at many powers of the original multiplier. The product of the possible exceptional primes is controlled by how far past the first crossing we are.

## A statement using just binary counts

For $z$ in a prime field write

~~~math
       S_m(z)=\ln\left|\left\{\sum_{i=0}^{m-1}b_i z^i:
                                               b_i\in\{0,1\}\right\}\right|.
~~~

Let $k\ge68$, $u=(\ln2)/k$ and $u_0=(\ln2)/68$. Use the [first width](all-strides-at-the-first-binary-crossing.md#statement-in-prime-cycles) $v_k$ where $S_m(z)<mu$ for some prime of $m^2$ bits and multiplier of order at least $m^2$. An empty minimum is infinity. Take **any** prime $p$ of at least $n$ bits and any $y$ of order at least $n$ with

~~~math
                            S_n(y)\lt nu .                                \tag{1}
~~~

No condition is imposed on the marked parts of zero sums. All asymptotic errors below are uniform as $k\to\infty$.

**Theorem 1.** If uniform exponential growth fails, then for arbitrarily large $K$, simultaneously for every integer $K-K^{2/3}\le k\le K$, the following holds. At every input (1) with $n\le k^{4/3}v_k$ there is a positive integer $a$ such that

~~~math
 \boxed{\begin{aligned}
            a&\le(1+o(1))n/v_k,
 \\ (1-O(k^{-1/3}))\,n\min\{q u,u_0\}
                &\le S_n(y^q)\le qS_n(y)
             &&(q\le k\text{ prime},\ q\nmid a).
 \end{aligned}}                                                       \tag{2}
~~~

In particular if $n\le k v_k/3$, then for **every prime** $k/2\le q\le k$,

~~~math
                           S_n(y^q)\ge n/100 .                         \tag{3}
~~~

For $n\le k^{4/3}v_k$ at most one prime in this interval can miss (3). For $n\le(2-\epsilon)v_k$ with fixed $\epsilon>0$ there are no exceptional primes at any scale in (2). At nonexceptional prime exponents up to $k/68$ the log counts are $(1+o(1))qS_n(y)$. The estimates apply in particular at $n=v_k$, where an input exists by definition. At the first crossing inside any one prime, the exceptional divisor is always one by (8) below. The word at $y^q$ has the **same number of bits** as the word at $y$.

The proof gives the following more general estimate independent of the failure hypothesis.

## A bound at every threshold and width

For $d\ge1$ let $h_d$ be the smallest positive log Mahler measure of an algebraic unit of degree at most $d$, using infinity for an empty set. This is a finite degree test since below any fixed bound the coefficients are bounded. Let $d_0=\lceil n/k^{4/3}\rceil$.

**Theorem 2.** At every input (1) for large enough $k$, $v_k$ is finite and there is a single integer $a\ge1$ satisfying

~~~math
                  a(v_k-1)<(1+o(1))n.                                \tag{4}
~~~

For every prime $q\nmid a$, put $`m_q=\min\{n,\lceil kn/q\rceil\}`$. Then

~~~math
 \boxed{\displaystyle
       S_n(y^q)\ \ge\ S_{m_q}(y^q)
        \ \ge\ m_q\big(\min\{q h_{d_0},u_0\}-O(k^{-4})\big).}         \tag{5}
~~~

In particular (3) follows outside the primes dividing $a$ whenever $h_{d_0}\ge 1/(40k)$. In Theorem 1 the width restriction ensures $d_0\le v_k$.

## Extending one lift past the original length

The estimates needed here concern the actual prime $p$. For a finite set of nonnegative integer positions $J$ let $S_J$ use only the bits on $J$. There is a nontorsion unit $\beta$ reducing to $y$ with

~~~math
 \begin{aligned}
    S_J(\beta)&\le S_J(y)+O(|J|k^{-4})
                             &&(J\subseteq[0,kn)),
    \\ S_j(\beta)&\lt ju             &&\text{for some } n\le j\le(1+o(1))n,
    \\ \deg\beta&=o(n/k^{4/3}).
 \end{aligned}                                                        \tag{6}
~~~

We first specify the lattice estimates at width $n$. For $w$ sites take the kernel of the integer reading map at $y$. At threshold $t$ use its greatest-rank minimizing sublattice for the cost

~~~math
                (w-\mathop{\mathrm{rank}}M)t+\ln\det M,
~~~

where the determinant is covolume in the span. Write $M$ for this minimizer at $n$ and $\lambda=\ln\sqrt2$, $D$ for its codimension and $G$ for the primitive gcd of its rows with positive leading coefficient. Write $f=\deg G$, $H_0=\ln M(G)$ for the log Mahler measure of this polynomial, and $E_G(w)$ for the log volume of its first $w$ coefficient shifts minus $wH_0$.

We have $G(y)=0$ and $G$ is monic with unit constant term. With $X=S_n(y)-nH_0$ and $\rho=S_n(y)/n$,

~~~math
        1\le f\le D,\qquad D\ln(1/\rho)\ll X,\qquad
                      E_G(n)\ll X\le S_n(y).                          \tag{7}
~~~

Indeed use the [lift at the original width and projection estimate (9)](the-original-prime-width-at-almost-every-dyadic-scale.md#a-modular-improvement-must-be-small). The argument at that step uses just the small rate, order at least $n$ and $\ln p\ge(n-1)\ln2$. It gives the same lattice at $\lambda$ on a nontorsion unit with log count $S_n(y)+o(D)$, since the threshold there is $\ln p/(5D)\gg n/D$ and $D\ll S_n(y)$. Apply the [two-block estimates (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) there and absorb $o(D)$. In particular $D=o(n/k)$.
For (6) we use the [weighted projection argument](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md). The gain that allows the endpoint $kn$ is visible in (7). The contribution of $knH_0$ to the log volume is at most $n\ln2-kX$, whereas the determinant excess at that longer width is only $O(X)$. The weighted projections keep the cost of comparing binary readings within this margin even when $X$ is tiny compared with $n$.

## The integer controlling all exceptions

Let $P$ be the minimal polynomial of the unit $\beta$ in (6), and let $a$ be the gcd of the positive exponents in $P$. Put $d=\deg P$. For any positive integer $r$ write

~~~math
 \gamma_r=\beta^r,\qquad E_r=\mathbb Q(\gamma_r),\qquad
              e_r=[\mathbb Q(\beta):E_r].
~~~

Then $e_r=r$ exactly when $r\mid a$. Indeed $P(T)=P_0(T^r)$ implies $P_0$ is irreducible and is the minimal polynomial of $\gamma_r$. Conversely when $e_r=r$ the substitution $T\mapsto T^r$ in the minimal polynomial of $\gamma_r$ gives a monic polynomial of degree $d$ vanishing at $\beta$.

At the crossing $j$ from (6), split the $j$ positions into classes modulo $a$. By independence of $1,\beta,\ldots,\beta^{a-1}$ over $E_a$ the count is exactly a product, so

~~~math
       ju>S_j(\beta)=\sum_{i=0}^{a-1}S_{l_i}(\gamma_a),\qquad
        l_i=\#\{0\le b\lt j:b\equiv i\bmod a\}.
~~~

Some positive $l_i\le\lceil j/a\rceil$ crosses at the nontorsion unit $\gamma_a$. By the [native characterization](all-strides-at-the-first-binary-crossing.md#the-unrestricted-width-and-its-realization), $v_k\le l_i$, giving (4).

There is a refinement entirely within the given prime. Let $v_k(p)$ be the first $m$ up to the bit length of $p$ at which some element of order at least $m$ crosses. Then **the same $a$** satisfies

~~~math
                    a(v_k(p)-1)<(1+o(1))n.                           \tag{8}
~~~

Indeed the order of $y$ is at least $kn$, since a smaller period would contradict (6) on just two sites. The count would be three in the prime field and four at $\beta$. For $a>1$ the above $l_i$ is at most $n$, the order of $y^a$ is at least $kn/a\ge l_i$, and the crossing descends by reduction. For $a=1$ use (1). Thus at the first crossing inside **any one prime** there are no exceptional primes in (5), since $v_k(p)=n>k$ forces $a=1$. In (8) it even suffices to minimize over the powers of $y$.

## A small count at another power

Let $q\nmid a$ be prime. Since $e=e_q<q$, choose integers $b,c$ with $be+cq=1$. Put $\gamma=\gamma_q$, $\eta=N_{\mathbb Q(\beta)/E_q}\beta$ and $\theta=\eta^b\gamma^c$. We have $\eta^q=\gamma^e$, hence

~~~math
         \theta^q=\gamma,\qquad \mathbb Q(\theta)=E_q,\qquad
                H(\gamma)=qH(\theta)\ge q h_{d_0}.                   \tag{9}
~~~

Here $H$ denotes log Mahler measure. The equality follows by summing over the embeddings of the same field. The last inequality uses (6).

For any nontorsion unit $\gamma$ and any positive length $m$,

~~~math
             S_m(\gamma)\ge m\min\{H(\gamma),u_0\}.                  \tag{10}
~~~

Indeed if the rate is at most $u_0$, the [Gaussian and binary inequalities](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#the-exact-cost-of-the-fixed-cutoff) give $H(\gamma)\le S_m(\gamma)/m$. Apply (6) on the positions $0,q,\ldots,(m_q-1)q$ and use (9)–(10). This proves (5).

If uniform growth fails, the [selection of thresholds](all-strides-at-the-first-binary-crossing.md#selecting-entire-intervals-of-thresholds) supplies the intervals in Theorem 1 with $h_{v_k}\ge(1-O(k^{-1/3}))u$. Now (5) gives the lower bound in (2), since $m_q=n$ for $q\le k$ and $d_0\le v_k$. For the upper bound use $S_n(y^q)\le S_{qn}(y)\le qS_n(y)$ by concatenation. Since $v_k>k$, (4) gives the claimed bound on $a$. Two distinct primes in $[k/2,k]$ have product greater than $(1+o(1))k^{4/3}$, proving the last exception estimate.

## What happens at a root

Suppose now that $p$ has exactly $n$ bits, $y=x^k$ satisfies the order condition, and every signed zero sum on $kn$ sites at $x$ has zero contribution from the multiples of $k$. The [peeling identity](one-residue-class-of-one-zero-sum-and-the-exact-cutoff.md#recovering-all-classes-by-peeling-off-just-the-first-one) gives (1) and injectivity of addition across the $k$ classes modulo $k$ on these sites.

The lower bound (5) holds **also with $x^q$ in place of $y^q$**, for the same $a$, provided $q\nmid k$. Indeed split the first $m_q$ sites for $x^q$ by the residue of their exponents modulo $k$. As $q$ is coprime to $k$, this gives

~~~math
      S_{m_q}(x^q)=\sum_{i=0}^{k-1} S_{t_i}(y^q),\qquad
           t_i=\#\{0\le b\lt m_q:b\equiv i\bmod k\}.
~~~

Each positive $t_i$ uses a mask at $y$ ending at $(t_i-1)q<n$. Apply (6), (9) and (10) to each of them and sum. Write $T_q(x)$ for all contributions on multiples of $q$ from signed zero sums on $qn$ sites. For $k/2\le q\le k$ satisfying the hypotheses of (3) and $q\nmid k$, peeling again gives

~~~math
   \ln|T_q(x)|\ge S_n(x^q)-\frac{\ln p-S_n(x^q)}{q-1}
                        \ge (1-O(1/k)) S_n(x^q)\ge n/101 .
~~~

This strengthens the [bound from refining the classes](the-bit-length-cost-of-each-extra-failed-stride.md#a-lower-bound-even-with-nonzero-answers) at such a prime. More generally this conclusion holds on the selected intervals whenever $q\nmid k$ and $n\le (1-\epsilon)qv_k$ for fixed $\epsilon>0$, by (4).

The estimates give positive rates at the powers. The original rate at $y$ can still be as small as $(1+o(1))(\ln2)/k$ in Theorem 1. Ruling out (1) for some fixed $k$ at all eligible inputs of the original bit length remains open.
