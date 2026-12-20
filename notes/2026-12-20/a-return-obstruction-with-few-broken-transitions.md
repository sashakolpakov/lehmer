# A return obstruction with few broken transitions

The [return criterion (4)](the-mean-of-one-randomly-enlarged-digit-box.md#one-return-probability) uses the successive powers of one multiplier. Allowing an arbitrarily slowly growing number of exceptions to the transition rule destroys every fixed saving in that criterion. The example can also exclude all signed relations of bounded support and bounded coefficients.

## Statement

Let $s(n)\to\infty$ and put

~~~math
       L=\ln n,\qquad D=\frac{n\ln 2}{L},\qquad
       q=\left\lfloor\min\{s(n),\sqrt L\}\right\rfloor,
       \qquad g=\lfloor q^{1/3}\rfloor.
~~~

For every sufficiently large $n$ there exist an $n$-bit prime $p$, an $`x\in\mathbb F_p^*`$ of order at least $n$, and distinct nonzero residues $a_0,\ldots,a_{n-1}$ with $a_0=1$ such that

~~~math
       \#\{0\le i\lt n-1:a_{i+1}\ne x a_i\}=q-1.
~~~

No nonzero integer vector $c$ supported on at most $g$ positions with coefficients of absolute value at most $g$ satisfies $\sum_i c_i a_i=0$ in the field. Nevertheless the set $A$ of ordinary binary sums of the list satisfies $\ln|A|=o(n)$.

For a uniform mask $I$ of size $\lfloor n/2\rfloor$, let $A_I$ use only the indicated positions and set $R_I=|nA+nA_I|/|nA|$. Here $nA$ denotes an $n$-fold sumset. Then for each fixed $a>0$,

~~~math
       \boxed{\displaystyle
          \ln\mathbb E R_I^{-a}
                         =-aD\ln(3/2)+o(D).}                         \tag{1}
~~~

At $a=1$ the expectation $\mathbb E R_I^{-1}$ is the probability of returning to $nA$ when a distinct residue of the enlarged set is sampled uniformly after choosing the mask. For each fixed $0<\delta<\ln 2$ we also have

~~~math
       \Pr\{R_I\le(3/2)^{(\ln2-\delta)n/L}\le \exp(-c_\delta qD)
                                                                        \tag{2}
~~~

with $c_\delta>0$. Thus even the [lower-tail criterion (2)](the-mean-of-one-randomly-enlarged-digit-box.md#a-sharp-mean-and-a-lower-tail-criterion) fails for this relaxation. The case of zero breaks remains open.

## Short rows with one common multiplier

Choose a prime $B$ with $e^{3\sqrt q}\le B\le 2e^{3\sqrt q}$. Choose integers $\lambda_1=1$ and $e^{\sqrt q}\le\lambda_\ell\le2e^{\sqrt q}$ for $2\le\ell\le q$ so that

~~~math
       \sum_\ell c_\ell\lambda_\ell\ne0
       \quad\text{if}\quad 0<|\mathop{\mathrm{supp}}c|\le g,
                \qquad c\in\mathbb Z^q,\quad \|c\|_\infty\le g.       \tag{3}
~~~

Indeed choose the last $q-1$ integers independently and uniformly. A relation involving any one of them has probability $O(e^{-\sqrt q})$ after conditioning on the others. The number of candidates is $\exp(O(g\ln q))$ and $g\ln q=o(\sqrt q)$. The first coordinate alone gives no relation.

Let $k$ be either of the two largest primes at most $(1-20/\sqrt q)D$. Both satisfy $k\sim D$. For any fixed $0<\eta<1$, the prime number theorem gives more than two primes between $1-\eta$ times this moving upper endpoint and the endpoint itself for all large $n$. We will choose between the two candidates when selecting $p$.

For now work with $\alpha=B^{1/k}$, of degree $k$ by Eisenstein. Take $q$ rows with lengths $r_1\ge\cdots\ge r_q$ as equal as possible, summing to $n$. Concatenate

~~~math
          \lambda_\ell,\ \lambda_\ell\alpha,\ \ldots,
                         \lambda_\ell\alpha^{r_\ell-1}
                         \qquad(1\le\ell\le q).
~~~

In column $0\le j<k$ put the positions of row exponent $tk+j$, with $t\ge0$ and $tk+j<r_\ell$. Their weights in the basis direction $\alpha^j$ are $w_{\ell,t,j}=\lambda_\ell B^t$. Write $W_j$ for their sum and $T_j$ for the number of terms of row one in this column. Since $r_q/k\to\infty$, every column occurs in every row. We have

~~~math
       \sum_j T_j=r_1,\qquad
       W_j\le 2q e^{\sqrt q} B^{T_j}.                                  \tag{4}
~~~

Any signed relation over $\alpha$ must vanish in each column. For a relation of the size in (3), the coefficient of $B^t$ in each column has absolute value at most $2g^2 e^{\sqrt q}<B$. Reducing modulo $B$ and dividing repeatedly shows that each such coefficient vanishes. By (3) this forces every entry of the relation to vanish.

## A prime preserving every reading

For either choice of $k$ consider all algebraic readings of the rows with integer digits from $-2n$ through $2n$. Their number is at most $\prod_j(4nW_j+1)$. By (4) its logarithm is at most

~~~math
     k(L+O(\sqrt q))+r_1\ln B
      \le n\ln2- (20\ln2-3-o(1))\frac n{\sqrt q}.                      \tag{5}
~~~

Here $k\sqrt q=o(n/\sqrt q)$ by $q\le\sqrt L$, and $r_1=\lceil n/q\rceil$. Every nonzero reading $z$ has nonzero integral norm with

~~~math
      \ln |\mathop{\mathrm{Norm}}(z)|
         \le k\ln(4n^2 e^{\sqrt q})+r_1\ln B=O(n).
~~~

Indeed each conjugate of $\alpha$ has modulus $B^{1/k}$. Each such norm therefore excludes only $O(1)$ primes of $n$ bits. For both candidates together (5) excludes $o(2^n/n)$ primes.

Exclude also the primes dividing $\prod_{j=1}^{n-1}(B^j-1)$, at most $O(n^2\ln B)$ of them. For the two candidate primes $k_1,k_2$, the number of integers below $2^n$ congruent to $1$ modulo both is at most $1+2^n/(k_1 k_2)=o(2^n/n)$. By the prime number theorem there are $\asymp 2^n/n$ primes between $2^{n-1}$ and $2^n$. We can therefore pick a remaining $p$ and a candidate $k$ with $k\nmid p-1$.

The map $z\mapsto z^k$ permutes $`\mathbb F_p^*`$. Take $x^k=B$ there. The order of $x$ equals that of $B$ and is at least $n$. Two readings with digits from $0$ through $2n$ are equal after sending $\alpha$ to $x$ exactly when they were equal before. A nonzero difference vanishing under the map would have norm divisible by $p$, since multiplication by that difference on $\mathbb Z[\alpha]/p\mathbb Z[\alpha]$ would be singular. The same argument preserves all the short-relation exclusions, hence distinctness and nonvanishing.

The reduced rows give our list. At a row junction write $r_\ell=tk+j$, $0\le j<k$. Then $t\ge1$ and

~~~math
      \lambda_{\ell+1}<\lambda_\ell B^t\le
              2e^{\sqrt q}B^{r_1/k}=n^{o(1)}.
~~~

Thus $\lambda_\ell B^t\alpha^j$ and $\lambda_{\ell+1}$ are unequal algebraic readings through cap $2n$, using row one. This proves that every junction breaks the transition. Finally $\ln|A|\le\sum_j\ln(1+W_j)\le O(k\sqrt q)+r_1\ln B=o(n)$.

## Exact counts and partial columns

Let $W_j(I)$ be the weight of the selected positions in column $j$. In row one the caps $n$ already fill the integer interval from $0$ through $n\sum_{t<T_j}B^t$ because $B\le n+1$. Every additional weight in that column is at most $2 e^{\sqrt q}B^{T_j-1}\le nB^{T_j-1}$. Adding any allowed consecutive multiples of such a weight keeps an interval, since successive translates overlap or touch. This also covers the extra copies at selected positions of row one. The columns vary independently and the prime preserves their counts. Hence exactly

~~~math
         R_I=\prod_{j=0}^{k-1}
                     \left(1+\frac{nW_j(I)}{1+nW_j}\right).           \tag{6}
~~~

All rows have identical ranges of $t$ in each column except possibly the single column $j=r_q\bmod k$. Indeed all longer rows add just the exponent $r_q$ to the common row. In each regular column a weight is at most $2W_j/(q-1)$ by comparing all rows at its own $t$. In the exceptional column use only $w\le W_j$. With $c_i=w_i/W_{j(i)}$ for a position $i$ this gives

~~~math
                \sum_i c_i^2\le\frac{2k}{q-1}+1=O(k/q),             \tag{7}
~~~

because the $c_i$ sum to one in each column. This estimate permits even a single position to dominate the partial column.

## The reciprocal moments

First select positions by independent fair bits. Put $F=\ln R_I$. The argument added to $1$ in each factor of (6) has mean $nW_j/(2+2nW_j)$, within $1/(2n)$ of $1/2$. Its variance is at most $\tfrac14\sum_{i:j(i)=j}c_i^2$. Taylor's formula for $\ln(1+z)$ on $[0,1]$ and (7) give

~~~math
         \mathbb E_{\rm ind} F=k\ln(3/2)+O(k/q).
~~~

Changing bit $i$ changes $F$ by at most $c_i$. Exposing the bits successively, each increment of the conditional mean is a fair choice of two opposite numbers of magnitude at most $c_i/2$. From $\cosh z\le e^{z^2/2}$,

~~~math
       \mathbb E_{\rm ind}\exp\{t(F-\mathbb E_{\rm ind}F)\}
                      \le \exp\left(\frac{t^2}8\sum_i c_i^2\right).
~~~

Conditioning on the balanced size costs at most $n+1$ for any nonnegative expectation. Taking $t=-a$ gives

~~~math
          \ln\mathbb E R_I^{-a}\le
                -ak\ln(3/2)+O_a(k/q+\ln n).
~~~

Under the balanced law each marginal is at most $1/2$. Concavity in each column gives $\mathbb E F\le k\ln(3/2)$, so Jensen gives the reverse bound $\ln\mathbb E R_I^{-a}\ge-ak\ln(3/2)$. This proves (1). For (2) the indicated threshold for $F$ lies below its independent mean by at least a fixed positive multiple of $k$ for large $n$. Optimizing the exponential bound at a negative $t$ of order $q$ gives probability $\exp(-\Omega_\delta(kq))$, which absorbs the balanced conditioning cost.
