# Covering small collision costs by a few sets of positions

For an odd prime $p$, put $n=\lceil\log_2p\rceil$ and take $x$ of order at least $n$ modulo $p$. On $F=[0,n)\cap\mathbb Z$ write $C_A$ for the probability of equal readings of two independent uniform subsets of $A$ under summation of the powers $x^i$. Put

~~~math
              B(A)=-\ln C_A,\qquad a=B(F)/n.
~~~

We consider $a\to0$. All error terms in the covering statement are uniform over the input and the set $A$.

## A small subset determines a larger set

Put $L=\ln(1/a)$. There is a list of $\exp(O(n\ln L/L^5))$ pairs $(S,U)$ with $S\subseteq U\subseteq F$ such that **every** $A\subseteq F$ admits a pair with

~~~math
  \boxed{\begin{aligned}
        S\subseteq A\subseteq U,\qquad
          |S|&\le \frac{2 B(A)}{aL^5},
        \\ B(S)\le B(A)\le B(U)&\le(1+O(\ln L/L))B(S),
                        \\ a|U|&\le(1+o(1))B(S).
        \end{aligned}}                                               \tag{1}
~~~

The rule producing $U$ from $S$ uses only the input and $S$. In particular, a set with $B(A)\le\mu na$ is contained in one of these sets of size at most $(\mu+o(1))n$, with at most a vanishing relative increase in collision cost. No positions need to be discarded. Below we describe the [sets attaining the coefficient bound](#the-sets-attaining-the-coefficient-bound) for a power of the collision probability.

## Estimates at a small lattice threshold

Take $h=\lfloor1/a\rfloor$, $v=h^{-1/2}$, $\tau=(\ln h)^{-6}$ and $\eta=(\ln L)/L$. For a set $I$ of positions let

~~~math
     K(I)=\min_M\{\ln\det M+v(|I|-\mathop{\mathrm{rank}}M)\},
~~~

where $M$ runs over sublattices of the integer relations on $I$. Use covolume in the span, with $\det 0=1$. Choose the largest-rank minimizer. Call the sites used by its vectors active. By [nesting of the minimizing lattices](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), an active site stays active on enlarging $I$. If $V$ is the active set of $I$, restriction to $V$ gives the largest-rank minimizer there, since any competitor can be padded with zeros. Thus

~~~math
                  K(I)=K(V)+v|I\setminus V|.                          \tag{2}
~~~

Write $t$ for the first slope on $F$, the least log covolume per rank of a nonzero relation sublattice. The [full word comparison (3)](the-full-mask-transition-at-the-original-width.md#comparing-the-first-slope-with-the-collision-count) gives $t\sim a$. Padding relations into $F$ gives $K(I)\ge t|I|$ since $t<v$ eventually.

At a uniform frequency $u$ modulo $p$ put

~~~math
    \theta_i=2\pi ux^i/p,\quad D_i=1-\cos\theta_i,\quad
    D_I=\sum_{i\in I}D_i,\quad
    \phi_I=\prod_{i\in I}(1-D_i/2).
~~~

Fourier inversion gives $C_I=\mathbb E\phi_I$. Thus $B$ is increasing under inclusion. Since $\phi_I\le e^{-D_I/2}$, the [scalar bound (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) yields

~~~math
    B(I)\ge f(I):=-\ln\mathbb E e^{-\tau D_I}
                \ge(1-O(\eta))K(I).                                  \tag{3}
~~~

When every site in $V$ is active in $V$, we will also use

~~~math
        -\ln\mathbb E\big[e^{-\tau D_V}\phi_V\big]
                           \le (1+O(1/L))K(V).                       \tag{4}
~~~

Indeed the expectation is the collision probability of sums on $V$ with independent digits each equal to a fair bit plus an independent Poisson variable of mean $\tau/2$. Their variances are bounded by one. If $`k=|V|-\mathop{\mathrm{rank}}M`$ for its minimizer, the [active coordinate and projection entropy bounds](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-deterministic-side) give

~~~math
     k\ln\frac{1}{1-e^{-2v}}\le2\ln\det M,\qquad
     H_{\rm Shannon}\le \ln\det M+O(k).
~~~

The projection bound uses only the covariance bound, so applies to these digits. Since $k=O(K(V)/L)$ and collision entropy is at most Shannon entropy, this proves (4).

## Positive correlations under the exponential weight

Let $\mathbb E_V$ denote expectation with density $e^{-\tau D_V+f(V)}$ relative to uniform frequency. For any sets $I,J$, even if they overlap,

~~~math
           \mathbb E_V(\phi_I\phi_J)
                    \ge \mathbb E_V\phi_I\,\mathbb E_V\phi_J.        \tag{5}
~~~

Here is the short form of the Ginibre argument. Both functions have nonnegative cosine coefficients, so it suffices to prove the covariance inequality for $\cos(2\pi bu/p)$ and $\cos(2\pi cu/p)$. Take two independent frequencies under this density. Twice the covariance is the expected product of the two differences. In the double sum substitute $u=s+t'$, $u'=s-t'$, a bijection since $p$ is odd. Abbreviate $\cos(2\pi bs/p)$ by $\cos_b(s)$ and likewise for sine. The product of differences becomes

~~~math
    4\sin_b(s)\sin_c(s)\sin_b(t')\sin_c(t').
~~~

Up to a positive constant the weight is

~~~math
      \exp\left(2\tau\sum_{i\in V}\cos_{x^i}(s)\cos_{x^i}(t')\right).
~~~

Expanding the exponential gives a sum of squares of real averages with nonnegative coefficients. Absolute convergence justifies summation. This proves (5).

## Selecting the pair

Begin $S$ with the inactive sites of $A$. By (2) and (3) there are at most $(1+O(\eta))B(A)/v$ of them. While some $i\in A\setminus S$ gives

~~~math
                  B(S\cup\{i\})-B(S)\ge aL^5,
~~~

adjoin such an $i$. There are at most $B(A)/(aL^5)$ additions. Since $aL^5=o(v)$ this proves the size bound in (1). For the resulting $S$ define

~~~math
       W=S\cup\{i\in F\setminus S:B(S\cup\{i\})-B(S)\lt aL^5\}.
~~~

We have $A\subseteq W$. Take $V$ to be the active sites in $W$ and set $U=S\cup V$. Every site of $A$ missed by $S$ was active in $A$, so nesting gives $A\subseteq U$.

Write $\nu$ for the law with density $\phi_S/C_S$ relative to uniform frequency. Its relative entropy is

~~~math
       D_{\rm KL}(\nu\Vert{\rm uniform})
             =B(S)+\mathbb E_\nu\ln\phi_S\le B(S).
~~~

Since relative entropy is nonnegative and $\phi_S\le e^{-D_S/2}$, we have $\mathbb E_\nu D_S\le2B(S)$. For $i\in W\setminus S$,

~~~math
       \mathbb E_\nu D_i
              =2\left(1-\frac{C_{S\cup\{i\}}}{C_S}\right)\le 2aL^5 .
~~~

Jensen under $\nu$ and $0\le\phi_S\le1$ imply

~~~math
    f(W)\le -\ln\mathbb E(\phi_S e^{-\tau D_W})
          \le B(S)+\tau\mathbb E_\nu D_W
          \le (1+2\tau)B(S)+2\tau aL^5|W|.                           \tag{6}
~~~

Now $a|W|\le(1+o(1))K(W)$ and $\tau L^5=O(1/L)$. Absorbing the last term using (3) gives

~~~math
          K(W)\le(1+O(\eta)) B(S),\qquad
          \tau\mathbb E_\nu D_W=O(B(S)/L).                           \tag{7}
~~~

This proves the last inequality of (1).

To control the collision cost itself use (5). Overlap of $S$ and $V$ can only decrease the product $\phi_S\phi_V$ relative to $\phi_U$. Therefore

~~~math
    C_U\ge \mathbb E(\phi_S\phi_V e^{-\tau D_V})
       \ge \mathbb E(\phi_S e^{-\tau D_V})\,
              \frac{\mathbb E(\phi_V e^{-\tau D_V})}
                   {\mathbb E e^{-\tau D_V}} .
~~~

The first factor is at least $\exp(-B(S)-O(B(S)/L))$ by Jensen and (7). The ratio is at least $\exp(-O(\eta) K(V))$ by (3) and (4). Since $K(V)\le K(W)$ by (2), we obtain (1).

Finally $B(A)\le na$ and $U$ is determined by $S$. The number of possible pairs is bounded by the sum of $\binom nj$ through $j\le2n/L^5$, which gives the stated list size.

## Reduction to the subsets of one set

For $qa=O(1)$, uniformly in $0\le k\le n$,

~~~math
        \ln\sum_{|A|=k}C_A^q
             =\max_{U\subseteq F,\ |U|\ge k}
                 \left\{\ln\binom{|U|}{k}-qB(U)\right\}
                     +O(n\ln L/L).
~~~

Indeed each $U$ gives the lower bound by taking all its $k$-subsets. For the upper bound use all pairs in (1). Each pair contributes at most $\binom{|U|}{k}C_S^q$, and $q(B(U)-B(S))=O(n\ln L/L)$. The log of the list size is smaller than this error bound. The same two comparisons with weights $(w-1)^{|A|}$ give, simultaneously for all real $w\ge1$,

~~~math
       \ln\sum_{A\subseteq F}(w-1)^{|A|}C_A^q
          =\max_{U\subseteq F}\{|U|\ln w-qB(U)\}
                  +O(n\ln L/L).
~~~

## The sets attaining the coefficient bound

Suppose $q\to\infty$, $qa\to c\in(0,\infty)$ and $k/n\to\alpha\in(0,1)$. Give each $k$-set $A$ weight $C_A^q$. Write $h_2(z)=-z\ln z-(1-z)\ln(1-z)$, with the continuous endpoint values. Then

~~~math
   \frac1n\ln\sum_{|A|=k} C_A^q\le
        \max_{\alpha\le u\le1}\{u h_2(\alpha/u)-cu\}+o(1),
       \qquad \mu=\min\{1,\alpha/(1-e^{-c})\}.                      \tag{8}
~~~

The maximum occurs uniquely at $u=\mu$, giving the [sharp coefficient bound (6)](the-zeros-of-a-generating-function-of-collision-counts.md#a-sharp-bound-at-one-subset-size).

Suppose equality holds up to $o(1)$ in (8). Assign each $A$ any witnessing pair in (1). Under the normalized weights, except with exponentially small probability for any fixed positive tolerance,

~~~math
        \frac{|U|}{n},\quad \frac{B(A)}{na},\quad
          \frac{B(S)}{na},\quad \frac{B(U)}{na}
                   \quad\text{are all within that tolerance of }\mu.   \tag{9}
~~~

In addition let $\mathcal T_U$ be any prescribed family of $e^{o(n)}$ subsets of $F$ for each $U$, with the size bound uniform in $U$. For each fixed $\epsilon>0$, except with probability $e^{-\Omega_\epsilon(n)}$,

~~~math
        \max_{T\in\mathcal T_U}
            \left||A\cap T|-\frac{k}{|U|}|U\cap T|\right|
                   \le\epsilon n.                                   \tag{10}
~~~

These conclusions include the branch $\alpha<1-e^{-c}$ where the optimal set has size strictly less than $n$.

To prove the assertions fix a pair with $|U|\ge k$ and write $u=|U|/n$ and $b=B(S)/(na)$. Its assigned sets have total weight at most

~~~math
         \binom{|U|}{k}e^{-qB(S)}
           \le\exp\{n(u h_2(k/|U|)-qa b)\}.
~~~

We have $b\ge u-o(1)$ by (1). Summing the subexponential list and differentiating the limiting expression in (8), whose derivative is $-\ln(1-\alpha/u)-c$, proves (8). For a fixed tolerance the exponent loses a fixed amount away from $u=b=\mu$ by compactness and uniqueness. The remaining costs in (9) differ from $b$ after normalization by $o(1)$, proving (9). For (10), among all $k$-sets in $U$ the fraction violating any one test is exponentially small by sampling without replacement. Indeed the count in $T$ has mean $k|U\cap T|/|U|$ and its conditional expectation on drawing the $k$ sites in order is a martingale with differences bounded by one. The subexponential number of tests and pairs preserves a fixed exponential loss in the last display. Normalizing by the sum in (8) proves (10).
