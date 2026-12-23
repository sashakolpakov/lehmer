# Exact Hamming distances inside every large set of equal words

## A finite test using one distance

Let $p$ be prime, $`n=\lceil\log_2 p\rceil`$ and $x$ of order at least $n$ modulo $p$. For binary words on $[0,n)$ put

~~~math
        [X]=\sum_{i\lt n}X_i x^i\bmod p,\qquad
        S=\ln|\{[X]\}|,\qquad k=2\lfloor S/4\rfloor .
~~~

Draw a word $X$ uniformly. Let $D(X)$ count words $Y$ with $[Y]=[X]$, the same number of ones as $X$, and Hamming distance **exactly** $k$. Write $`D_I(X)`$ for the count requiring also $Y=X$ off an interval $I$. For all sufficiently large bit lengths $k>0$ since $S\ge\ln(n+1)$.

**Dichotomy.** If uniform exponential growth holds, there is an absolute $C$ such that at every sufficiently large input, for every center $X$, even dropping the restriction on the number of ones,

~~~math
          \#\{Y:[Y]=[X],\ d(X,Y)=j\}
                         \le (Cn/j)^{j/2}\qquad (1\le j\le n).       \tag{1}
~~~

If growth fails, then at **every sufficiently large bit length** there are inputs with order greater than $p^{1/3}$ and $S=o(n)$ for which, with probability tending to one, simultaneously for every interval $I$ of length $\lfloor n/2\rfloor$,

~~~math
       \boxed{\displaystyle
       \ln D_I(X)=k\ln(n/S)+o(k),\qquad
       \ln D(X)=k\ln(n/S)+o(k).}                                    \tag{2}
~~~

The error is additive on the scale $k$, even though $\ln(n/S)$ tends to infinity. In particular restricting **all changes** to any chosen half of the word costs at most a factor $e^{o(k)}$. For an unconstrained uniform $k$-set of changes that restriction has probability $\exp(-k\ln2+o(k))$.

Hence even the following weaker assertion would suffice for growth. For some fixed $\eta>0$ and every sufficiently large input, at least half of all centers have

~~~math
                         D(X)\le (n/k)^{(1-\eta)k}                    \tag{3}
~~~

**whenever $k/n$ is sufficiently small**. Indeed (2) would violate it. The general upper bound (3) is open. The point of (2) is that the same near-maximal counts would persist after severe restrictions on the possible neighbors.

## The upper bound for arbitrary centers

Let $r$ be the largest size of a set of positions with distinct binary sums. At any input, any distance $j\ge1$ and even any **target** sum, we have

~~~math
           \#\{Y:[Y]=u,\ d(X,Y)=j\}
                          \le (C_0 n^2/(rj))^{j/2}.                  \tag{4}
~~~

Indeed flipping position $i$ adds $`\sigma_i x^i`$ with $`\sigma_i=1-2X_i`$. Give a set of $l$ flips weight $t^l$. By nonnegativity the desired count times $t^j$ is at most the generating polynomial at $t>0$ for all sets taking $X$ to $u$. Fourier inversion and $`|1+t e^{\mathrm i v}|\le\exp(t\cos v+t^2/2)`$ bound that polynomial by

~~~math
      e^{nt^2/2}\mathbb E_{a\bmod p}
                         \exp\left(t\sum_{i\lt n}\cos(2\pi a x^i/p)\right).
~~~

The signs disappear. The [translated dissociated set estimate](../2026-12-20/a-sharp-transition-for-the-largest-fourier-coefficient-on-the-prime-cycle.md#the-upper-estimate-under-uniform-growth) bounds the log of the expectation by $O(n^2t^2/r)$. Take $t=\sqrt{rj}/(4n)$. Uniform growth gives $r\gg n$ by the shattering bound in that proof. This gives (4) and (1).

## The profile in each large family

Here are the stronger conclusions underlying (2). Use any sequence with the binary equality partition on **all $n$ sites** agreeing with that at a nontorsion algebraic unit $\alpha$ of degree $d$ and $H=\ln M(\alpha)$, where

~~~math
         H\to0,\qquad S_0=nH,\qquad d\ln(6n)=o(S_0).
~~~

Under failure these are available with order greater than $p^{1/3}$ by the [long reductions](sparse-sums-exclude-binary-matroids-on-every-positive-fraction-of-the-powers.md#proof-of-the-equivalence), increasing the starting bit length for each successive unit. We use

~~~math
           S_0\le S\le S_0+d\ln(6n)
~~~

by the [ordinary count (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) and the [embedding bound](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget).

Take **any** family $\mathcal F$ of words all giving the same sum, with

~~~math
                    |\mathcal F|\ge 2^n\exp(-S-o(S)).
~~~

In the count $`D_I`$ allow only partners in $\mathcal F$ and replace $k$ by an even $j$. Denote the resulting count for $X\in\mathcal F$ by $`D_{I,j}^{\mathcal F}(X)`$. For a fixed $`0<\epsilon<1`$ take all intervals of length $m\ge\epsilon n$ and $\epsilon S\le j\le S/\epsilon$. Set $s=mS/n$ and

~~~math
           \Phi(j,s)=
            \begin{cases}
              j(1+\ln(s/j)),&j\le s,
              \\ s,&j\ge s .
            \end{cases}
~~~

Then for all but a vanishing fraction of $X\in\mathcal F$, simultaneously for all these choices,

~~~math
      \boxed{\displaystyle
           \ln\frac{D_{I,j}^{\mathcal F}(X)}{\binom mj}
                         =-\Phi(j,s)+o(S).}                          \tag{5}
~~~

For any fixed error tolerance $\delta S$ the exceptional fraction is at most $`e^{-c_\delta S}`$ for sufficiently large inputs. The upper estimate holds for every $X$ and without requiring equal numbers of ones. In the lower estimate, when $j\le s$, one may even confine the changes to **any** subinterval of $I$ of length $\lfloor jn/S\rfloor$.

The same holds for a fixed number of disjoint intervals, prescribing a separate such $j$ in each, requiring the same weight on each interval and no changes elsewhere. Use the product of the binomial coefficients and the sum of the $\Phi$ terms. In the lower bound the sum on each interval can be preserved separately as well.

Taking $j=k$ in (5) gives (2) by Stirling's formula. A uniform word belongs to a sufficiently large fiber except with probability at most $e^{-\sqrt S}$, since the fibers of size below $2^n e^{-S-\sqrt S}$ contain that fraction at most. Thus (2) uses no prior choice of family.

## Counts on an interval and across its ends

We can work entirely at $\alpha$ using the equality partition. On any interval of length $m$ take the sign pattern from any center. By the same argument as in (4), now with the character torus of $\mathbb Z[\alpha]$, the number $D$ of choices of $j$ flips giving any prescribed increment satisfies

~~~math
             \ln D\le -j\ln t + mt^2/2 + m P_\alpha(t).
~~~

Here $`P_\alpha`$ is the limiting log moment per site of the sum of the real parts of the characters. The interval may be shifted because multiplication by the unit $\alpha$ is an automorphism. Finite log moments per site are bounded above by the limit by superadditivity. The [limiting pressure theorem (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) gives $`P_\alpha(H)=o(H)`$, so $`P_\alpha(t)\le(t-H)_++o(H)`$ for $t\ge0$ by monotonicity and the derivative bound one. Set $t=\max(H,j/m)$. Since $`j=O_\epsilon(S)`$ and $`m\gg_\epsilon n`$, Stirling gives

~~~math
        \ln D\le \ln\binom mj-\Phi(j,mH)+o(S).
~~~

Replacing $mH$ by $s$ changes this by $o(S)$ since $\Phi(j,\cdot)$ is 1-Lipschitz.

We also need the following two bounds on ordinary words.

* On any interval of length $l\le n$ every given sum has at most $2^l\exp(-lH+o(S))$ words. In Fourier inversion take absolute values and use
  $`|\cos(\pi v)|\le\exp(-H(1-\cos(2\pi v)))`$ for $H\le1/4$, by squaring. The same pressure estimate applies.
* At every cut $b$ there are at most $(6n)^d$ possible prefix sums of words of a fixed total sum. Indeed fix a reference word of that sum. The difference of prefix sums divided by $\alpha^b$ is an algebraic integer. Its absolute value in each embedding is at most $n$, using the prefix representation for modulus at least one and the negative suffix representation for modulus at most one. The embedding count follows by packing since a nonzero difference has absolute norm at least one. For example, in each real or complex coordinate subdivide the real components into intervals of length $1/2$, so points in the same box differ by less than one in each embedding.

Thus prescribing a bounded number of cuts costs only $\exp(o(S))$ possibilities for all interval sums within a fixed total. This proves the simultaneous upper estimate by multiplication of the individual bounds.

## Lower bound at exact distances

In each prescribed interval choose a subinterval of length

~~~math
                   l_i=\min(m_i,\lfloor j_i n/S\rfloor).
~~~

Let $`l=\sum l_i`$. Each $`l_i\gg_\epsilon n`$. Partition $\mathcal F$ by the word **outside** these subintervals, the sums on each subinterval, and their numbers of ones. There are at most

~~~math
                     2^{n-l}\exp(-(n-l)H+o(S))
~~~

parts by the two bounds above, cutting at all endpoints. Prescribing the numbers of ones costs only $(n+1)^{O(1)}$. Consequently the fraction of $\mathcal F$ in parts smaller than $2^l e^{-lH-\delta S}$ is at most $e^{-\delta S+o(S)}$ for each fixed $\delta>0$.

On the $l$ inside sites use the product $T$ of independent uniform flips of exactly $`j_i`$ positions in each subinterval. It is a symmetric Markov operator. The [negative eigenvalue bound for even distances](../2026-12-16/packing-balanced-collisions-of-one-prescribed-sparse-arity.md#the-negative-spectrum-at-sparse-even-distances) gives every eigenvalue at least

~~~math
              -\max_i(Cj_i/l_i)^{j_i/2}=-e^{-\omega(S)} .
~~~

Indeed each factor has spectrum in $[-1,1]$ and a negative product requires a negative factor. The last estimate uses $`j_i\gg_\epsilon S`$ and $`j_i/l_i=O_\epsilon(H)`$.

Regard a remaining part $V$ as a subset of the inside cube. Let $B$ consist of points of $V$ with $`T\mathbf1_V`$ below $e^{-lH-2\delta S}$. Write $`\beta=|B|/2^l`$. Using uniform measure,

~~~math
  \beta^2-e^{-\omega(S)}\beta
      \le\langle\mathbf1_B,T\mathbf1_B\rangle
      \le\langle\mathbf1_B,T\mathbf1_V\rangle
      \le\beta e^{-lH-2\delta S}.
~~~

Thus at most a fraction $2e^{-\delta S}$ of $V$ is bad. Every other point has at least

~~~math
                   e^{-lH-2\delta S}\prod_i\binom{l_i}{j_i}
~~~

partners satisfying the stronger restrictions. For each interval,

~~~math
   \ln\binom{l_i}{j_i}-\ln\binom{m_i}{j_i}-l_i H
     =j_i\ln(l_i/m_i)-l_i H+o(S)
     =-\Phi(j_i,m_iS/n)+o(S).
~~~

The number of choices of intervals, subintervals and distances is polynomial in $n$ for a bounded number of intervals, hence $\exp(o(S))$. A union bound and then arbitrary fixed $\delta$ prove (5).
