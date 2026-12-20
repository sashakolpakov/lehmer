# One low rank matrix after erasing an arbitrary set of positions

Choose which powers to ignore **before** imposing an energy cutoff on the characters. Even if the erased positions have arbitrarily large total energy, we get a single rank bound for all the remaining character readings after a further small deletion. There is no randomness in the conclusion. We prove it by sampling columns, with a bound for the selection bias when one keeps only independent rows.

## The prime cycle

Use the [sequence from the sampled rank theorem](exact-rank-of-all-short-phase-rows-on-a-spaced-sample.md#one-rank-in-the-prime-cycle) under failure of uniform exponential growth. Thus $n=\lceil\log_2p\rceil$, the order of $x$ is at least $n$, and $b$ is the ceiling of the base-two logarithm of the number of binary sums on the first $n$ powers. We have $b\to\infty$, $b=o(n)$.

Delete any $o(n)$ sites from $[0,n)$, leaving a set $V$. Take $C>0$ fixed and form the matrix of **all** rows

~~~math
      a(\xi,\psi)=\big(\langle \xi x^i/p+\psi\rangle\big)_{i\in V},
         \qquad \sum_{i\in V}a_i(\xi,\psi)^2\le Cn/b,                 \tag{1}
~~~

where $\xi\in\mathbb F_p$, $\psi\in\mathbb R/\mathbb Z$ and $\langle t\rangle$ denotes the representative in $[-1/2,1/2)$. There is one set $W\subseteq V$ such that

~~~math
   \boxed{\displaystyle
          |V\setminus W|=o(n),\qquad
          \dim_{\mathbb R}\mathop{\mathrm{span}}
                  \{a(\xi,\psi)|_W:\text{(1) holds}\}=o(b).}          \tag{2}
~~~

This applies to all frequencies whose exponential sum on $V$ has modulus within $8Cn/b$ of its maximum, by choosing the turn making the sum positive. The more elementary [common deletion bound](the-squared-mass-of-cyclic-phases-on-a-sparse-sample.md#a-deterministic-consequence-after-deleting-positions) controls individual entries. Here no size lower bound on any entry is needed to witness high rank.

For example, a positive result would follow if for each sufficiently sparse input one could delete $o(n)$ sites initially and find rows as in (1) whose rank on **every** remaining set of at least $|V|-\delta n$ columns is at least $\delta b$, for some absolute $C,\delta>0$. With $\psi=0$ it suffices to witness rank by reducing the integer matrix $p a$ modulo any prime, since a nonzero minor then also works over the reals. Establishing such a lower bound remains open.

## Paying for the rows that survive selection

Let $A$ be any finite real matrix on $v$ columns, with row squared norms at most $E$ and entries of modulus at most $h$. Fix an order of its rows. Sample columns independently with probability $q$, giving $J$. Write $r(J)$ for the rank after restriction to $J$ and $I(J)$ for the indices of the greedy row basis in the given order. Then

~~~math
  \boxed{\displaystyle
       \mathbb E\sum_{i\in I(J)}\sum_{j\in J} A_{ij}^2
                    \le(qE+h^2)\,\mathbb E r(J).}                  \tag{3}
~~~

Indeed $`I(J\setminus\{j\})\subseteq I(J)`$ because independence of a row from its predecessors survives adding columns. Charge the terms for which $`i\in I(J\setminus\{j\})`$ first. That event is independent of retaining $j$, so their expected contribution is at most

~~~math
          q\sum_{i,j} A_{ij}^2\Pr(i\in I(J))\le qE\,\mathbb E r(J).
~~~

For the remaining terms the column must lower the rank when removed, hence belongs to every column basis. There are at most $r(J)$ such columns. Each removes only one index from $I(J)$, proving (3).

Let $r_D(J)$ denote the rank on $J$ of just the rows whose squared norm on $J$ is at most $D>0$. Deleting the selected rows exceeding that cutoff costs at most their count, giving

~~~math
             \mathbb E r_D(J)
                   \ge \big(1-(qE+h^2)/D\big)\mathbb E r(J).         \tag{4}
~~~

This estimate holds even if the original matrix has far more rows than columns.

## From a random sample to a common large set

In (1) choose a finite basis of the original rows on $V$ for $A$. This preserves the unrestricted rank on every subset of columns. Take $v=|V|$, $q=b/v$, $h=1/2$, $E=Cn/b$ and $D=4(C+1)$. Thus (4) gives $\mathbb E r_D(J)\ge\frac12\mathbb E r(J)$ eventually.

Given $|J|=k\in[b/2,2b]$, the distribution is uniform on the $k$-subsets of $V$. The probability that a uniform $k$-subset of the full interval lies in $V$ is $e^{-o(b)}$, by the product of the successive sampling probabilities. Apply the [sampled rank bound with free phase](exact-rank-of-all-short-phase-rows-on-a-spaced-sample.md#free-phase-and-absolute-value) with gap zero. For each fixed positive tolerance the exceptional probability is exponentially small in $b$, uniformly in this range. Otherwise on a subsequence of violating sizes one can pass to a limit of $k/b$ in $[1/2,2]$ and apply the bound there. Conditioning on lying in $V$ preserves exponential decay. Since $r_D(J)\le|J|$ and the binomial tails outside this range contribute $o(b)$ by Cauchy–Schwarz, we obtain

~~~math
                       \mathbb E r(J)=o(b).
~~~

Finally let $\overline J$ consist of the columns of $A$ in the linear span of its columns on $J$. A column outside this span increases rank when added, and the same test without the column itself is independent of its retention. Thus

~~~math
 \begin{aligned}
       \mathbb E(v-|\overline J|)
         &=\frac{1-q}{q}\mathbb E\#\{j\in J:r(J\setminus\{j\})\lt r(J)\}
       \\ &\le \frac{1-q}{q}\mathbb E r(J)=o(n).
 \end{aligned}
~~~

Take a realization making $r(J)/b+(v-|\overline J|)/n$ no larger than its expectation and set $W=\overline J$. This proves (2).
