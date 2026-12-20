# A fixed energy test from the rank of random columns

## A question in the prime cycle

Let $p$ have $n$ bits and $x$ have order at least $n$ modulo the prime $p$. Write

~~~math
       S=\ln\left|\left\{\sum_{i\in I}x^i:I\subseteq[0,n)\right\}\right|,
                  \qquad m=\lceil S/\ln2\rceil .
~~~

Use the centered residue $[y]_p\in(-p/2,p/2]$.

**Sufficient assertion.** For some absolute $\delta>0$, at all sufficiently large eligible inputs with $m\le\delta n$, there are $m$ residues $a_1,\ldots,a_m$ such that the integer matrix $B_{ji}=[a_j x^i]_p$ satisfies

~~~math
  \boxed{\displaystyle
       \sum_{j,i} B_{ji}^2\le np^2/64,\qquad
       \mathop{\mathrm{rank}}_{\mathbb F_2}(B_I)\ge m/2
                  \quad\text{whenever }|I|\ge n/2 .}                  \tag{1}
~~~

Here $B_I$ keeps the columns in $I$. The binary rank is taken only after centering the integer representatives. The energy constraint is on the entire matrix. Equivalently the average squared Euclidean norm of the rows after division by $p$ may be as large as $n/(64m)$.

This assertion is equivalent to uniform exponential growth of the ordinary subset sums. Necessity is immediate since under uniform growth no input qualifies for small enough $\delta$. We prove sufficiency below. One may instead use $m=2l$, where $l$ is the first size with $4^l D_l\ge1$ in the [disjoint pair test](the-first-size-at-which-disjoint-equal-sums-beat-four-to-the-minus-size.md#a-test-using-two-consecutive-integers), and omit inputs with no such size. The construction of the matrix in (1) at all qualifying inputs is open.

The quantitative statement is stronger. For arbitrary $m$ and any $m$ residues, put

~~~math
    E=p^{-2}\sum_{j,i} B_{ji}^2,\quad
    U(y)=\sum_{i\lt n}(1-\cos(2\pi y x^i/p)),\qquad
    F(u)=-\ln\mathbb E_y e^{-u U(y)} .
~~~

For $0<a<b\le1/2$ sample a Poisson number of columns of mean $4(b-2a)n$ independently and uniformly with replacement, where $b\ge 2a$. Use $\mathcal R$ for their binary rank, zero for an empty sample. Then for every $z>0$,

~~~math
   \boxed{\displaystyle
    -\tfrac12\ln\mathbb E 2^{-\mathcal R}
       \le F(b)-F(a)+zbE+m\ln\Theta(z),\qquad
       \Theta(z)=\sum_{t\in\mathbb Z}e^{-zt^2}.}                      \tag{2}
~~~

The formula uses the probability of a return with Poisson steps, so no asymptotic error enters the estimate.

## The cost of recording the integer readings

At each site take an independent Poisson number of mean $b$ of fair signed steps. Write $W_i$ for the signed total at site $i$. Then $\Pr(\sum_i W_i x^i=0\bmod p)=e^{-F(b)}$ by Fourier inversion. Define $F_B(b)$ by requiring also $BW=0$ over the integers. In character coordinates this adds a torus of dimension $m$ to the prime cycle. Write $Y=(y,t)$ with $t$ uniform in $(\mathbb R/\mathbb Z)^m$ and

~~~math
       c_i(Y)=\cos\left(2\pi(yx^i/p+t\cdot B_{\cdot i})\right),
       \qquad U_B(Y)=\sum_{i\lt n}(1-c_i(Y)).
~~~

Thus $\exp(-F_B(b))=\mathbb E_Y e^{-bU_B(Y)}$. This transform is nonnegative at every character. Consequently, given the modular return, the most probable integer reading is zero by the triangle inequality on the other Fourier coefficients.

Given the modular return, $BW/p$ is integral. Its second moment is at most $b E$. Indeed let $v$ be any real vector and add $\tau v_i$ in radians to the unaugmented phases $\theta_i=2\pi yx^i/p$. The negative second derivative at $\tau=0$ of the averaged transform, divided by the probability of modular return, is the conditional second moment of $v\cdot W$. In the integral the extra factor is

~~~math
       b\sum_i v_i^2\cos\theta_i
                        -b^2\left(\sum_i v_i\sin\theta_i\right)^2
                         \le b\|v\|^2 .
~~~

Use the rows of $B/p$ and sum. The conditional entropy of $BW/p$ is therefore at most $zbE+m\ln\Theta(z)$ by comparison with the product discrete Gaussian of parameter $z$. Since minus the log maximum probability is bounded by entropy, we obtain

~~~math
                   F_B(b)-F(b)\le zbE+m\ln\Theta(z).                  \tag{3}
~~~

## An exact average over the possible signs

On two independent augmented characters use $(Y,Z)\mapsto(Y+Z,Y-Z)$. Conditional on the output, the input is uniform over a translate of the kernel. Since $p$ is odd the kernel consists of adding the same two-torsion torus element to both inputs. The resulting signs are

~~~math
               \sigma_i=(-1)^{\epsilon\cdot B_{\cdot i}},
                            \qquad \epsilon\in\mathbb F_2^m
~~~

with $\epsilon$ uniform. We have

~~~math
       U_B(Y+Z)+U_B(Y-Z)\le 2(U_B(Y)+U_B(Z))
~~~

by the cosine addition formula and $1-uv\le(1-u)+(1-v)$ for $u,v\le1$.

Put $d=b-2a\ge0$. The part of the exponent with coefficient $2a$ can now be bounded using the output. For the remaining part, let $w_i$ be the sum of the two input cosines at one chosen preimage, so $|w_i|\le2$. The average over the fiber satisfies

~~~math
 \begin{aligned}
       e^{-2dn}\mathbb E_\epsilon
                    \exp(d\sum_i \sigma_i w_i)
         &\le e^{-2dn}\mathbb E_\epsilon
                    \exp(2d\sum_i\sigma_i)
         \\ &=\mathbb E_\epsilon
                    \exp(-4d\,|\{i:\sigma_i=-1\}|)
         \\ &=\mathbb E 2^{-\mathcal R}.
 \end{aligned}                                                         \tag{4}
~~~

For the inequality expand the exponential. An average of any product of signs is zero or one, so replacing every $w_i$ by two gives an upper bound term by term. For the final equality use independent Poisson counts of mean $4d$ at the sites. The exponential is the probability of avoiding every negative sign. For a given sample, the probability that $\epsilon$ annihilates all sampled columns is exactly $2^{-\mathcal R}$.

The output is Haar distributed. Integrating gives

~~~math
           e^{-2F_B(b)}\le e^{-2F_B(a)}\mathbb E 2^{-\mathcal R}.
~~~

Use $F_B(a)\ge F(a)$ and (3) to prove (2).

## From random columns to a fixed fraction

Let $R$ be the minimum binary rank on at least $(1-\eta)n$ columns, with $0<\eta<1$. Until the sampled rank reaches $R$, at least a fraction $\eta$ of all columns lie outside the current span. Each successive sample therefore increases rank with conditional probability at least $\eta$ until that time. Coupling with independent uniform random variables and thinning the Poisson count gives

~~~math
            \mathbb E 2^{-\mathcal R}
                  \le 2^{-R}+\exp(-2\eta(b-2a)n).                     \tag{5}
~~~

Indeed the rank dominates a Poisson count of mean $4\eta(b-2a)n$ stopped at $R$, and $2^{-\min(X,R)}\le 2^{-R}+2^{-X}$.

Now suppose uniform growth fails. On the [sequence in the Fourier transition proof](a-sharp-transition-for-the-largest-fourier-coefficient-on-the-prime-cycle.md#the-lower-and-upper-sides-of-the-transition) we have $S\to\infty$, $S=o(n)$ and

~~~math
              F(S/n)=S-o(S).
~~~

Indeed the log mean for the positive cosine exponential is $o(nH)$ at a weight $H$ with $nH\sim S$, and it is $n$-Lipschitz in the weight. Also $F(b)\le S$ for $0\le b\le1/2$. To see this, replace $e^{-b(1-\cos\theta)}$ by its lower bound $1-b+b\cos\theta$ at each site. The product is then the characteristic function of the difference of two independent binary sums with digit bias $\beta$ chosen by $2\beta(1-\beta)=b$. Their collision probability is at least $e^{-S}$ by Cauchy–Schwarz.

Use $a=S/n$, $b=5a/2$, $\eta=1/2$ and $z=4$. For either choice of $m$ we have $m\ln2\sim S$, by the [first-crossing asymptotic (4)](the-first-size-at-which-disjoint-equal-sums-beat-four-to-the-minus-size.md#locating-the-first-crossing) for the second choice. If $R\ge m/2$, (5) gives $-\tfrac12\ln\mathbb E 2^{-\mathcal R}\ge S/4-o(S)$. Thus (2) forces

~~~math
          \frac En\ge
             \frac1{10}\left(\frac14-\frac{\ln\Theta(4)}{\ln2}\right)
                         -o(1)>\frac1{64}                              \tag{6}
~~~

eventually. For the last strict inequality, $\ln\Theta(4)\le2e^{-4}/(1-e^{-12})<1/25$ since $t^2\ge1+3(t-1)$ for positive integers $t$, and $\ln2>2/3$. This contradicts (1) and proves sufficiency.

The energy and rank in (1) are measured at the **same** multiplier. No change to a larger field and no estimate for an infinite family of powers of two is required for that test.
