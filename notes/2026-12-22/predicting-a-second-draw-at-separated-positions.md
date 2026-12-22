# Predicting a second draw at separated positions

The [resampling criterion](how-much-of-one-coordinate-can-zero-relations-capture.md#returning-to-a-fixed-number-of-draws) asks for a lower bound on how many occurrences can change while fixing a sum. We give an alternative sufficient inequality, an **upper** bound on how much revealing one draw changes the predictions at remote positions. The contribution of nearby positions is controlled unconditionally. The radius removed is a positive fraction of the typical spacing at the largest length tested.

## Two tests with distant positions

Take $n$ weights $`a_0,\ldots,a_{n-1}`$ in an abelian group. Write $`I_1,\ldots,I_j`$ for independent uniform draws from the indices, $N$ for the count vector and $Z$ for the sum of the drawn weights. Put

~~~math
 \begin{aligned}
      u_b&=\mathbb E[N_b\mid Z],&
      w_b&=\mathbb E[N_b\mid Z,I_1],
      \\ d_j&=\frac1j\sum_b\mathbb E(N_b-u_b)^2,&
      T_j(r)&=\mathbb E\sum_{|b-I_1|\ge r}(w_b-u_b)^2 .
 \end{aligned}
~~~

There is also a signed statistic involving just the first two draws, for $j\ge2$,

~~~math
       B_j(r)=(j-1)\mathbb E\left[
            \mathbf1_{\{|I_1-I_2|\ge r\}}(w_{I_2}-u_{I_2})\right].
~~~

The two vectors are computed before $`I_2`$ is disclosed. In particular $`B_j`$ can have cancellation. These quantities can all be evaluated with finite rational arithmetic using only the partitions of words by their sums.

At an $n$-bit prime take $`a_i=x^i`$ with order of $x$ at least $n$. Write $`s=n^{-1}\log_2|\Sigma|`$ for the ordinary binary support per site in bits, and $A=\ln(1/s)$. Use

~~~math
   j_0=\lceil n s^{2-1/49}\rceil,\qquad
   j_1=\left\lceil\frac{4ns}{1+A}\right\rceil,\qquad
   r=\left\lfloor\frac{n}{10^4 j_1}\right\rfloor .
~~~

**Sufficient bound.** To prove uniform exponential growth it would suffice to establish, at all sufficiently large inputs with $A$ sufficiently large,

~~~math
       \boxed{\displaystyle
          \min\{T_j(r),B_j(r)\}
                   \le\frac{d_j}{48}+\frac{j}{100j_1}
                       \qquad(j_0< j\le j_1).}                      \tag{1}
~~~

It suffices to check orders above $p^{1/3}$. We will show that a sequence violating growth forces **both** statistics to exceed the right hand side at the same length. The estimate for the whole range in (1) remains open.

## Exact increments

For any list of weights and $j\ge2$,

~~~math
 \boxed{\begin{aligned}
      T_j(0)&=j d_j-(j-1)d_{j-1},
      \\ B_j(0)&=(j-1)(d_j-d_{j-1}).
 \end{aligned}}                                                     \tag{2}
~~~

Indeed after disclosing $`I_1`$ the remaining counts conditioned on their sum give exactly the experiment of length $j-1$. The conditional variance identity proves the first line. Also

~~~math
        \mathbb E u_{I_2}=\frac1j\mathbb E\sum_b u_b^2
                   =1+\frac{j-1}{n}-d_j
~~~

by exchangeability and the multinomial second moment. The analogous expectation after disclosing $`I_1`$ is $`1+(j-2)/n-d_{j-1}+1/n`$, since $`I_2`$ hits $`I_1`$ with probability $1/n$. This proves the second line.

Equivalently for the conditional covariance matrix $`K=\mathop{\mathrm{Cov}}(N\mid Z)`$,

~~~math
       T_j(r)=\frac1j\mathbb E\sum_{\substack{a,b\\ |a-b|\ge r}}
                      \frac{K_{ab}^2}{u_a}.
~~~

Use zero for a zero denominator. Indeed $`\Pr(I_1=a\mid Z)=u_a/j`$ and $`w_b-u_b=K_{ab}/u_a`$ when $`I_1=a`$, by weighting the conditional word law by the number of copies of $a$.

## Removing the whole neighborhood

For any integer $r\ge1$ with $jr/n\le1/3$ we have

~~~math
 \boxed{\displaystyle
        (j-1)(d_j-d_{j-1})\le
             \min\{T_j(r),B_j(r)\}+40jr/n.}                         \tag{3}
~~~

For $`B_j`$ bound $`w_{I_2}-u_{I_2}`$ by $`w_{I_2}`$ in the omitted pairs. Conditional on $`I_1=a`$ and $`I_2=b`$, the expectation of $`w_b`$ is at most $`1+(j-2)/n+\mathbf1_{\{a=b\}}`$. Indeed subtract the known occurrence and apply the conditional second moment calculation in (2) to the remaining count of $b$, dividing its second moment by its mean. There are at most $2r$ choices of $b$ per $a$, giving a total cost at most $6jr/n$.

For $`T_j`$ the immediate gain from disclosing the draw itself can be large. We show that this gain, even including its neighbors, is at most $`d_j+40jr/n`$. Write $`w_b=\mathbf1_{\{b=I_1\}}+v_b`$. On the near set $`|b-I_1|<r`$, expand the squares and discard the terms $`-2u_bv_b`$. The terms involving $`v_b`$ cost at most

~~~math
   2\mathbb E v_{I_1}+\mathbb E\sum_{|b-I_1|\lt r}v_b^2
     \le 2\frac{j-1}{n}+2r\left(\frac{j-1}{n}
                     +\frac{(j-1)(j-2)}{n^2}\right)\le 6jr/n .
~~~

This uses conditional Jensen on the remaining counts given $`I_1`$. For $`U_b=\sum_{|a-b|<r}u_a`$, averaging the squares of $`\mathbf1_{\{b=I_1\}}-u_b`$ on the near set gives

~~~math
       1-\frac{2}{j}\mathbb E\sum_b u_b^2+
                          \frac1j\mathbb E\sum_b u_b^2 U_b
       \ \le\ d_j+\frac1j\mathbb E\sum_b u_b^2(U_b-1)_+ .             \tag{4}
~~~

Partition the sites into consecutive blocks of $r$ sites, shortening the last one if necessary. Enlarge each block by its two adjacent blocks when present. In the enlarged block $D$ write $`U_D=\sum_{a\in D}u_a`$ and $`m_D=j|D|/n`$. The contribution to the last sum from the original block is at most $`U_D^2(U_D-1)_+`$. The function $`x^2(x-1)_+`$ is convex on the positive half-line. Since $`U_D`$ is the conditional mean of a binomial count with mean $`m_D`$, its contribution in expectation is at most

~~~math
                  m_D^3+2m_D^2\le3m_D^2 .
~~~

Here $`m_D\le3jr/n\le1`$ and the third and second factorial moments give the first bound. Since $`\sum_D m_D\le3j`$ counting the enlargements with multiplicity, the last term in (4) is at most $27jr/n$. This proves the stated bound for the near set. Subtract $`d_j`$ in the first identity of (2) to obtain (3).

## A weighted form of the test

Let $\theta=1/48$ and set

~~~math
       e_j=\left[\min\{T_j(r),B_j(r)\}
                 -\theta d_j-\frac{j}{100j_1}\right]_+ .
~~~

On the [long reductions](what-one-sum-determines-at-the-matching-length.md#the-choice-of-inputs) that exist under failure of uniform growth, we prove

~~~math
     \boxed{\displaystyle
           \sum_{j=j_0+1}^{j_1}
                  \left(\frac{j_1}{j}\right)^\theta
                            \frac{e_j}{j-1}\ge\frac45}               \tag{5}
~~~

eventually. In particular even an upper bound of $3/4$ for the sum at all sufficiently large inputs with $A$ sufficiently large would suffice.

Indeed these reductions satisfy $s\to0$, $ns^2\to\infty$. By the [upper and lower bounds (4) and (6)](how-much-of-one-coordinate-can-zero-relations-capture.md#returning-to-a-fixed-number-of-draws),

~~~math
       d_{j_0}\ll s^{1/48}(1+A)^2,\qquad
       d_{j_1}\ge 1-\frac{\ln 2}{4}-o(1).
~~~

For the first bound $`j_0/(n H^{2-1/48})\to0`$ since $s\sim H/\ln2$ for log Mahler measure $H$. For the second, $`d_j`$ is at least the expected fraction changed on resampling with fixed sum, because squared integer differences dominate absolute differences. Use $`\ln(n/j_1)\sim A`$ in (6).

Now $r\ge1$ eventually and $`jr/n\le j/(10^4j_1)`$. Thus (3) gives

~~~math
       \left(1-\frac{\theta}{j-1}\right)d_j
           \le d_{j-1}+\frac{e_j+0.014\,j/j_1}{j-1}.
~~~

The product of the reciprocal factors from $j$ through $`j_1`$ is $`(1+o(1))(j_1/j)^\theta`$, uniformly in the range by summing the logarithms. The initial term contributes $o(1)$ since

~~~math
  (j_1/j_0)^\theta s^{1/48}(1+A)^2
           \ll s^{1/48-1/49}(1+A)^2\to0 .
~~~

The term with coefficient $0.014$ contributes at most $0.014/(1-\theta)+o(1)$ by summing $j^{-\theta}$. Subtraction from the lower bound on $`d_{j_1}`$ proves (5). The [two-position chain](a-two-position-chain-interpolates-coordinate-capture.md#the-chain-for-one-sum) gives the spectral description when the neighborhood is retained.
