# What one sum determines at the matching length

Let $p$ be an $n$-bit prime and $x$ a multiplier of order at least $n$. Use

~~~math
  \Sigma=\left\{\sum_{i\in J}x^i:J\subseteq[0,n)\right\},\quad
  S=\log_2|\Sigma|,\quad A=\ln(n/S),\quad
  k=1+\lceil S^2/n\rceil .
~~~

Draw independent uniform indices $`I_1,I_2,\ldots`$ in $[0,n)$. Let $`N_j`$ be their vector of counts through time $j$ and $`Z_j`$ the sum of the first $j$ sampled powers. Throughout, entropies use natural logarithms. Put

~~~math
  C_j=\mathsf H(N_j),\qquad V_j=\mathsf H(Z_j),\qquad
  v_j=V_j-V_{j-1}=\mathsf I(I_1;Z_j).
~~~

## A single coefficient and a sufficient inequality

The [sparse digit detector](detecting-one-sparse-digit-by-a-low-rank-projection.md#a-sufficient-inequality-on-the-prime-cycle) sharpens (1) below to $`v_k=2A+o(1)`$. The integer series argument here also bounds all alternatives in a fiber, which is used in the [two-radius comparison](a-disjoint-matching-at-every-length-above-the-counting-threshold.md#two-evaluations-of-one-generating-polynomial).

On the [long reductions](#the-choice-of-inputs) available if uniform exponential growth fails, $A\to\infty$ and

~~~math
 \boxed{\displaystyle
    2A-\tfrac23\ln A-2\ln\ln A-O(1)
         \ \le\ v_k\ \le\ 2A+o(1).}                                \tag{1}
~~~

In particular the first draw is located to within a factor $O(A^{2/3}(\ln A)^2)$ of the intrinsic ambiguity of its location among the $k$ draws, measured by the exponential of conditional entropy. The [earlier bound at all primes](amplifying-matching-and-guessing-a-hidden-position.md#one-early-increment-at-the-matching-length) gave a lower bound with leading term $A$.

Consequently the following **open inequality** for any fixed $\epsilon>0$ would prove uniform exponential growth. An absolute $C$ is allowed, and it suffices to test orders greater than $p^{1/3}$ at all sufficiently large primes.

~~~math
 \boxed{\displaystyle
   \mathsf H(I_1\mid Z_k)\ \ge
                 \ \ln k+(\tfrac23+\epsilon)\ln(1+A)-C .}             \tag{2}
~~~

Conversely uniform growth implies (2) for every fixed $\epsilon>0$ with a suitable $C$, since $A$ is then bounded and $k/n$ bounded. For the lower bound on entropy here use $`\mathsf H(I_1\mid Z_k)\ge\mathsf H(I_1\mid N_k)\ge \ln k-(k-1)/n`$.

We also prove a statement about **every** alternative word with a given sum at a shorter length. This will give a second sufficient inequality involving only the largest number of changes in one fiber.

## An integer series for the possible changes

Use $n$ powers in either of two settings.

* At a nontorsion algebraic unit $x$, take $\sigma=\ln M(x)$ sufficiently small.
* At an odd $n$-bit prime as above take $\sigma=\gamma$, the [local cutoff](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle). This is the minimum of $1/100$ and the log Mahler measures of nontorsion units of degree at most $n/20$ reducing to $x$. Assume some nonempty set of the first $n$ positions has log binary support per site at most $(\ln 2)/68$. The full set qualifies when $S/n\le1/68$.

Write $R=\ln(e/\sigma)$. For an absolute $a>0$ set $`z_0=a\sigma/R^{1/3}`$ and $`B=nz_0^2`$. We claim that

~~~math
 \boxed{\displaystyle
   W(z)=\sum_{\substack{u\in\mathbb Z^n\\\sum_i u_i x^i=0}}
                 z^{\|u\|_1},
   \qquad \ln W(z)\ll nz^3/\sigma
                   \quad(0\lt z\le z_0).}                            \tag{3}
~~~

In particular the coefficient sizes in the relations are **unrestricted**.

Take a uniform character of the additive field at a prime, or a Haar character of $\mathbb Z[x]$ at a unit. Write $`\theta_i`$ for its angle at $x^i$, $`X=\sum_i\cos\theta_i`$ and $`X_2=\sum_i\cos(2\theta_i)`$. For $`0<t\le 4z_0`$ use

~~~math
                \ln\mathbb E e^{tX}\le nt^2/4+O(nt^3/\sigma).
~~~

At a prime this is the [quadratic term in (4)](../2026-12-19/gaussian-deviations-on-arbitrary-masks-of-powers.md#the-coefficient-of-the-quadratic-term). At a unit use the [normalized pressure estimate](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#arbitrary-gaps-between-the-selected-positions) with $H=\sigma$ and $`\ln I_0(t)\le t^2/4`$ by the series of the circle average. The error $\sigma\exp(-c(\sigma/t)^3)$ there is $O(t^3/\sigma)$ on decreasing $a$. Indeed $y^3 e^{-c y^3}\ll e^{-c y^3/2}$ and $y=\sigma/t\ge R^{1/3}/(4a)$.

The absolutely convergent Poisson kernels give

~~~math
 \begin{aligned}
   W(z)&=\mathbb E\prod_i\frac{1-z^2}{1-2z\cos\theta_i+z^2},

   \\ \ln\prod_i\frac{1-z^2}{1-2z\cos\theta_i+z^2}
      &=2zX-nz^2+z^2X_2+O(nz^3).
 \end{aligned}
~~~

Doubling the character preserves its law in both settings. Apply Hölder with exponents $1+z$ and $1+1/z$ to the two random terms in the exponential. The first costs $nz^2(1+z)+O(nz^3/\sigma)$ in the logarithm, the second $O(nz^3)$. Cancellation with $-nz^2$ proves (3).

## Counting all alternatives to a random word

For any vector $N$ of nonnegative counts totaling $j$ let $\mathcal F(N)$ be the set of nonnegative integral vectors of total $j$ giving the same sum. Put

~~~math
    r(N,N')=\tfrac12\|N-N'\|_1,\qquad
    M_j=\max_{N'\in\mathcal F(N_j)} r(N_j,N').
~~~

Thus $`M_j`$ counts how many draws one can replace after canceling common terms with multiplicity. We start with **one uniform word**. Conditioning two independent words on equal sums, as in the [disjoint lists estimate](../2026-12-20/an-exponential-bound-for-disjoint-lists-at-every-prime.md#the-range-obtained), would weight the fibers differently.

For every $`0<z<1`$ and every integer $j\ge1$ we have

~~~math
 \boxed{\displaystyle
   \mathbb E\sum_{N'\in\mathcal F(N_j)}
       \left(\frac{nz^2}{j}\right)^{r(N_j,N')}
       \le W(z).}                                                   \tag{4}
~~~

Indeed for a fixed difference $`u=N_j-N'`$ the positive and negative parts must each have total $`r=\|u\|_1/2`$. Its occurrence requires that $`N_j`$ contain the positive part. The probability is at most

~~~math
      \mathbb E\prod_i\binom{N_{j,i}}{u_i^+}
       =\frac{j(j-1)\cdots(j-r+1)}{n^r\prod_i(u_i^+)!}
       \le(j/n)^r
~~~

for $r\le j$, and zero otherwise. Each such difference specifies at most one alternative. Summing proves (4), including the unchanged word.

It follows, with $\ln^+ b=\max(0,\ln b)$, that

~~~math
 \begin{aligned}
 E_j&:=C_j-V_j=\mathsf H(N_j\mid Z_j)
     \le\ln\mathbb E|\mathcal F(N_j)|
     \le\ln W(z)+j\ln^+(j/(nz^2)),
 \\ \Pr(M_j\ge r)&\le W(z)(j/(nz^2))^r\qquad (j\lt nz^2,\ r>0).
 \end{aligned}                                                     \tag{5}
~~~

The first line uses the log of the fiber size and Jensen. The second uses just the largest term. In particular at $1\le j\le B/2$, taking $z=\sqrt{2j/n}$, we have

~~~math
   \Pr(M_j\ge r)\le
       \exp\left(Cj\sqrt{j/n}/\sigma-r\ln 2\right),\qquad
   \mathbb E M_j\le C'j\sqrt{j/n}/\sigma.                            \tag{6}
~~~

For the mean use Jensen directly on $`\mathbb E 2^{M_j}\le W(z)`$. There is no rounding error even at bounded $j$.

## From an average to one coefficient

Taking $`z=\min(\sqrt{j/n},z_0)`$ in (5) proves

~~~math
       \frac{E_j}{j}\le
         \ln^+(j/B)+C\min\left(\frac{\sqrt{j/n}}{\sigma},
                                     \frac{B}{jR^{1/3}}\right).      \tag{7}
~~~

Write $`c_j=C_j-C_{j-1}`$ and $`D_j=c_j-v_j`$. The [coefficient identity](an-exact-information-benchmark-for-the-abel-polynomial.md#the-coefficient-bound), in nats, gives

~~~math
    c_j=\ln(n/j)+\mathbb E\ln(1+\mathrm{Bin}(j-1,1/n)),
    \qquad D_j=\mathsf I(I_1;N_j\mid Z_j)\ge0 .
~~~

In particular $`E_l=\sum_{j=1}^l D_j`$. The sequence $`v_j`$ is nonincreasing by data processing on adding an independent draw. For $i\ge j$ the binomial term is nondecreasing, so $`D_i\ge D_j-\ln(i/j)`$. This gives a finite Tauberian estimate at every integer $h\ge0$,

~~~math
      D_j\le \frac{E_{j+h}}{h+1}+\ln(1+h/j).                        \tag{8}
~~~

No monotonicity of the losses $`D_j`$ is assumed. With $U=\ln^+(j/B)$ we obtain

~~~math
  \boxed{\begin{aligned}
    D_j&\ll (j/n)^{1/4}/\sqrt{\sigma}
                                      &&(1\le j\le B/2),
    \\ D_j&\le U+2\ln(1+U)+O(1)           &&(j\ge1).
  \end{aligned}}                                                     \tag{9}
~~~

For the first take $h=\lfloor j(\sqrt{j/n}/\sigma)^{1/2}\rfloor$. Then $j+h\le B$ and the two terms in (8) have the required size, including when $h=0$. For the second take $h=\lfloor (1+U)j\rfloor$. In (7) at $j+h$ the minimum is bounded, while the first term is at most $U+\ln(2+U)$. The factor $(j+h)/(h+1)$ is at most $1+1/(1+U)$. The last term in (8) contributes at most one more logarithm of $2+U$.

## The choice of inputs

If uniform growth fails we may take nontorsion algebraic units of degree $d$ with $\sigma=\ln M(x)\to0$ and [arbitrarily long prime reductions](localization-of-the-posterior-for-ordinary-powers.md#at-the-crossings-under-failure-of-uniform-growth) of order above $p^{1/3}$. Choose $d\ln(20n)=o(\sqrt{n\sigma})$, $n\sigma^2\to\infty$, and $S\sim n\sigma/\ln2$ as there, converting the support logarithm to bits. For any fixed number of draws at most $2n$ the fibers agree exactly between unit and reduction. Indeed a nonzero difference at the unit has absolute norm at most $`e^{n\sigma}(4n)^d<p`$. The same applies to binary sums. We may therefore use (9) at the unit even when estimating the information at its reduction.

Now $\ln(n/k)=2A+o(1)$ and $R=A+O(1)$. Hence

~~~math
       c_k=2A+o(1),\qquad U=\tfrac23\ln A+O(1).
~~~

This proves (1) by (9) and implies $`\mathsf H(I_1\mid Z_k)\le\ln k+\tfrac23\ln A+2\ln\ln A+O(1)`$. It contradicts (2) for every fixed $\epsilon>0$.

There is a list interpretation. Rank the possible indices in decreasing order of conditional probability given $`Z_j`$, breaking ties by index. If $Q$ is the rank of the true first index, then for every $b>1$

~~~math
             \Pr(Q>bj)\le \frac{D_j+1/e}{\ln b}.                   \tag{10}
~~~

In fact let $`q=N_{j,I_1}/j`$ and $`p_*= \Pr(I_1=i\mid Z_j)`$ evaluated at $`i=I_1`$. Then $`Q\le1/p_*`$ and $q\ge1/j$. The mean of $`\ln(q/p_*)`$ is $`D_j`$ and the mean of its negative part is at most $1/e$, by conditioning on $`N_j`$ and using $u\ln(1/u)\le1/e$ with $`u=q/p_*`$. This proves (10). Thus at the matching length on these reductions a list of $\lceil k A^b\rceil$ indices catches at least $1-2/(3b)-o(1)$ of the first draws for fixed $b>2/3$.

## A sufficient count with no probabilities on the alternatives

At a prime, call a word of length $j$ replaceable if **some** other word of that length uses no index from the original word and has the same sum. Each original word is counted once even if there are many replacements. Write $`P_j`$ for the fraction of replaceable ordered words, with repetitions allowed. Thus $`P_j=\Pr(M_j=j)`$.

Fix any function $f:[0,\infty)\to[1,\infty)$ bounded on bounded intervals and tending to infinity. For instance one can take $f(A)=\ln(e+A)$. The following assertion is **equivalent** to uniform exponential growth. There exists a constant $C$ such that for every sufficiently large eligible input there is an integer $j$ with

~~~math
  \boxed{\displaystyle
     1\le j\le C\,\frac{S^2}{n(1+A)^{2/3}f(A)},\qquad
                          P_j\ge e^{-10j}.}                        \tag{11}
~~~

Again one may test just orders greater than $p^{1/3}$.

To prove sufficiency take the long reductions above. Uniformly over the displayed range $j=o(B)$. In (5) choose

~~~math
        z=\min\{z_0,(\sigma j/n)^{1/3}\}.
~~~

Then $\ln W(z)\ll j$ and

~~~math
  P_j^{1/j}\ll\max\left(\frac jB,
                        \left(\frac{j}{n\sigma^2}\right)^{1/3}\right)
                     =o(1).
~~~

This contradicts (11) even with any fixed exponent in place of $10$.

Conversely there always exist two ternary count vectors in $`\{0,1,2\}^n`$ with equal count totals, equal sums and Hamming distance at least $n/20$ for sufficiently large $n$. Some fiber has size at least $3^n/((2n+1)p)$, whereas the ball of radius $\lfloor n/20\rfloor$ has size at most $(n+1)(40e)^{n/20}$, which is smaller. Cancel common terms. The two remaining vectors have disjoint supports and equal total $n/40\le j\le 2n$. Every permutation of the first one has a replacement. Thus

~~~math
         P_j\ge\frac{j!}{2^j n^j}
                \ge\left(\frac{j}{2en}\right)^j\ge e^{-10j}.
~~~

When $S\gg n$ this length is allowed by (11) on choosing $C$ sufficiently large. The open part is forcing such a fraction of replaceable words at the stated length when $S/n$ is small.
