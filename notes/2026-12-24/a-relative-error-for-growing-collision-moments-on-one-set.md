# A relative error for growing collision moments on one set

## A generating function at a growing power

On a list $`y_1,\ldots,y_n`$ in an abelian group let $C(I)$ be the probability that two independent uniform subsets of $I\subseteq[1,n]$ give the same sum. For an integer $k\ge1$ put

~~~math
        G(z,k)=\sum_{I\subseteq[1,n]} z^{|I|} C(I)^k .
~~~

All $k$ pairs use the same positions. For any list the lower bound $`C(I)\ge2^{-|I|}`$ gives $G(z,k)\ge(1+z2^{-k})^n$ when $z\ge0$.

**Theorem.** Let the list consist of any distinct powers of a nontorsion algebraic unit of log Mahler measure $h$. For each fixed $`0<\epsilon<1`$, for all sufficiently small $h>0$ and all sufficiently large $k$, uniformly for $z\ge0$ with $\ln(1+z)\le(1-\epsilon)kh$,

~~~math
 \boxed{\displaystyle
      n\ln(1+z2^{-k})\le\ln G(z,k)
          \le n z\,2^{-k}(1+O_\epsilon(e^{-c_\epsilon k})) .}         \tag{1}
~~~

Here $`c_\epsilon>0`$. The two thresholds depend only on $\epsilon$. There is no lower bound on $nz2^{-k}$. The same theorem holds for any reduction preserving which binary sums are equal. It also holds directly for any selection from the first $N$ powers at a sufficiently large $N$-bit prime and multiplier of order at least $N$, with $h$ tending to zero below the local cutoff specified below.

The [earlier moment comparison (9)](../2026-12-19/counting-and-covering-masks-with-small-subset-sums.md) has a pressure error that can be large on the scale $nz2^{-k}$. Here we bound small products and large products of characteristic functions separately under a change of measure. The result gives [the count of rare sets](the-number-of-small-binary-sumsets-below-the-growth-scale.md) when the sample size is itself small compared to $nh$.

## Two estimates for one character

Write $\mu$ for Haar probability on the character group and $`c_i(\chi)=\Re\chi(y_i)`$. We need just the following two estimates, uniformly for every subset $A$ of positions. The first must also hold with $\chi$ replaced by $\chi^l$ for each fixed positive integer $l$.

~~~math
 \begin{aligned}
   \ln\mathbb E_\mu \exp\left(h\sum_{i\in A}c_i\right)
        &\le o(1) h |A| ,
   \\ \ln\mathbb E_\mu \exp\left(t\sum_{i\in A}c_i\right)
        &\le C(t^2/h)|A|\qquad(0\lt t\le h).
 \end{aligned}                                                       \tag{2}
~~~

Here $o(1)$ tends to zero as $h\to0$ and $C$ is absolute. For units these follow from the [comparison for arbitrary gaps](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#arbitrary-gaps-between-the-selected-positions), the [limiting pressure (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) and the [uniform small-parameter bound (1)](../2026-12-19/a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#the-uniform-bound). Taking a positive integer power preserves Haar law on this torus.

For prime cycles take $h$ at most the minimum of $1/100$ and the log measures of nontorsion units of degree at most $N/20$ reducing to the multiplier, using just the cap for an empty list. Use the [critical bound on every mask](../2026-12-19/the-collision-rate-on-a-random-set-of-powers.md#a-one-sided-theorem-at-every-prime) and the [quadratic consequence of (1)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle). For the latter, the exponential differs from the product of $`1+t c_i`$ by at most a factor $`\exp(O(t^2|A|))`$. In the signed bound at the cutoff $\gamma\ge h$, the term $\gamma\exp(-c(\gamma/t)^3)$ is $O(t^2/\gamma)$. Each fixed positive harmonic preserves Haar law once the prime exceeds it. The lower threshold on the prime here depends only on $\epsilon$.

For any probability law $\nu$ on one character, with relative entropy $D=D(\nu\Vert\mu)$, (2) gives

~~~math
       \sum_i v_i\,\mathbb E_\nu c_i
          \le C(t/h)\sum_i v_i + D/t
               \qquad(0\le v_i\le1,\ 0\lt t\le h).                      \tag{3}
~~~

Indeed apply the entropy inequality to each subset and average over subsets with inclusion probabilities $`v_i`$. The entropy inequality follows by comparison with the probability tilted by the exponential in (2).

Put $`w_i=(1+c_i)/2`$. Given any fixed $a,\eta>0$ there is $\xi>0$ such that, for sufficiently small $h$, every subset $A$ satisfies

~~~math
       \sum_{i\in A}\nu\{w_i\ge1-\xi\}
                    \le \eta |A|+(1+a)D/h.                           \tag{4}
~~~

Use the trigonometric polynomial

~~~math
     \left|\frac1L\sum_{j=0}^{L-1}e^{ij\theta}\right|^2
        =\frac1L+\sum_{l=1}^{L-1}\frac{2(L-l)}{L^2}\cos(l\theta).
~~~

It is nonnegative and at least $1/(1+a)$ when $(1+\cos\theta)/2\ge1-\xi$ for $\xi$ sufficiently small. Choose $L$ large enough that $`(1+a)/L<\eta/2`$, and then choose $\xi$. Apply the entropy inequality at $h$ to each harmonic. Its entropy cost is multiplied by the cosine coefficients, whose sum is below one. This proves (4).

## Several characters with a common law

Let $\mathbb P$ be any joint law of $k$ characters $`\chi_1,\ldots,\chi_k`$ with finite relative entropy $K$ against $\mu^k$. No independence or permutation symmetry is assumed. Expose the characters in order. Let $`\nu_j`$ be the conditional law at step $j$ given the preceding characters and $`D_j=D(\nu_j\Vert\mu)`$. The chain rule gives $`\sum_j\mathbb E D_j=K`$. Write

~~~math
   Y_{i,0}=1,\qquad
   Y_{i,j}=\prod_{v=1}^j w_i(\chi_v),\qquad Y_i=Y_{i,k}.
~~~

For each sufficiently small fixed $a>0$ we will prove, for large $k$ and small $h$ and $0\le\ln(1+z)\le kh$,

~~~math
 \boxed{\displaystyle
     \mathbb E\sum_i\ln(1+zY_i)
        \le nz2^{-k}(1+O_a(e^{-c_a k}))+
             \left(a+\frac{1+2a}{1-2a}\right)\frac{K\ln(1+z)}{kh}.}           \tag{5}
~~~

All expectations in this section use $\mathbb P$. The estimate charges the same entropy budget to all $n$ sites together.

### Sites with large product

Choose $`0<\lambda<1`$ so small that $2\lambda^a\le e^{-3}$. Use (4) with $\eta$ small enough that $(1+a)/(1-\eta/\lambda)\le1+2a$. Fix the resulting $\xi\in(0,1)$ and put $\delta=(1-\xi)^{ak}$.

Call step $j$ a success at site $i$ if $`w_i(\chi_j)\ge1-\xi`$. Its conditional probability is $`p_{ij}`$. At each step use (4) on the set of sites with $`p_{ij}>\lambda`$, which is known given the past. Its size is at most the sum of these probabilities divided by $\lambda$. Absorbing the first term on the right in (4) shows that the expected number of successes on such sites, summed over all steps, is at most $(1+2a)K/h$.

At a fixed site the probability of at least $ak$ successes at steps with $`p_{ij}\le\lambda`$ is at most $2^k\lambda^{ak}\le e^{-3k}$. Indeed any specified $l$ steps all having such a success has probability at most $\lambda^l$ by successive conditioning. A site with $`Y_i\ge\delta`$ has at most $ak$ failures. Except on the last exceptional event it therefore has at least $(1-2a)k$ successes with $`p_{ij}>\lambda`$. Consequently

~~~math
    \mathbb E\#\{i:Y_i\ge\delta\}
         \le n e^{-3k} +\frac{1+2a}{1-2a}\frac K{kh}.               \tag{6}
~~~

### Sites with small product

Set $B=1+z$ and $t=B k\delta h/a$ and $u=1/2+C t/(2h)$ with $C$ from (3). Since $B\le e^{kh}$ and $\delta=(1-\xi)^{ak}$, we have $B\delta\le e^{-c k}$ for a positive $c$ depending on $a$ once $h$ is sufficiently small. For large $k$ we have $`0<t<h`$ and $`u<1`$. Use the functions

~~~math
                 V_j(y)=\min(\delta,y u^{k-j}).
~~~

At step $j$ write $`v_i=Y_{i,j-1}u^{k-j}`$. If $`u v_i\ge\delta`$, then $`V_j(Y_{i,j})\le V_{j-1}(Y_{i,j-1})`$ deterministically. On the other sites $`v_i\le2\delta`$, and $`V_j(Y_{i,j})\le v_i w_i(\chi_j)`$. Apply (3) conditionally with weights $`v_i/(2\delta)`$ on those sites and zero elsewhere. This gives

~~~math
   \mathbb E\left[\sum_i V_j(Y_{i,j})\ \middle|\ \chi_1,\ldots,\chi_{j-1}\right]
          \le \sum_i V_{j-1}(Y_{i,j-1})+\delta D_j/t .
~~~

Iteration gives

~~~math
    \mathbb E\sum_i\min(\delta,Y_i)
        \le n u^k + \frac{aK}{Bkh},\qquad
    u^k=2^{-k}\left(1+O_a(k^2 B\delta)\right).
~~~

Now use

~~~math
    \ln(1+zY_i)\le z\min(\delta,Y_i)
                      +\ln(1+z)\,\mathbf1_{\{Y_i\ge\delta\}}.
~~~

Together with (6) and $z/B\le\ln(1+z)\le z$ this proves (5).

## Returning to the generating function

Fourier inversion gives $`C(I)=\mathbb E_\mu\prod_{i\in I}w_i`$. Therefore

~~~math
           G(z,k)=\mathbb E_{\mu^k}\prod_{i=1}^n(1+zY_i).
~~~

Use the joint law with density $`\prod_i(1+zY_i)/G(z,k)`$ against $\mu^k$. Then

~~~math
            \ln G(z,k)=\mathbb E\sum_i\ln(1+zY_i)-K .
~~~

Choose $a$ sufficiently small that $(1-\epsilon)(a+(1+2a)/(1-2a))\le1$. Equation (5) absorbs the entire entropy term for every $z$ in (1), proving that bound.

## The full transition

If the log binary count of the entire list is at most $(1+o(1))nh$, then as $h\to0$ and $k\to\infty$, uniformly in $\lambda\ge0$,

~~~math
       \boxed{\displaystyle
         \frac{\ln G(e^{\lambda kh}-1,k)}{nkh}
                         =(\lambda-1)_++o(1).}                        \tag{7}
~~~

Indeed $C(I)\ge\exp(-(1+o(1))nh)$ for every $I$ by Cauchy–Schwarz, giving the lower bound along with the empty set. The left side is nondecreasing and 1-Lipschitz in $\lambda$ by the product formula, since the logarithmic derivative of each factor with respect to $\lambda$ is between zero and $kh$. At $\lambda=1-\epsilon$ the bound (1) divided by $nkh$ is $O(e^{kh}2^{-k})=o(1)$. Let $\epsilon\downarrow0$. No restriction on the size of $kh$ is needed.
