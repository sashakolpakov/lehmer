# Charging one endpoint in sparse entropy recovery

## An estimate from the large coefficients

Let $\alpha$ be a nontorsion algebraic unit with log Mahler measure $H\to0$. Write $L=\ln(1/H)$. Use any real additive functional on $\mathbb Z[\alpha]$ whose values $`v_i`$ on $\alpha^i$ satisfy

~~~math
                   v_0=1,\qquad \sum_{i\ge0} v_i^2\ll1/H .
~~~

One choice is the [normalized contracting projection](counting-possible-replacements-of-one-sparse-digit-at-once.md#a-deterministic-bound-for-a-group-of-sites). Take integer positions $[0,n)$ and a subset size $r$ with

~~~math
              d=\ln(nH/r),\qquad d/L\to b\in(0,1].
~~~

For any law on the $r$-subsets $A$, put

~~~math
       Z=\sum_{i\in A}\alpha^i,\qquad
             \mathcal D=\ln\binom{n}{r}-\mathsf H(A).
~~~

Use the cutoff $a=\exp(-\sqrt L)$ and the near-one tolerance $\delta=a^{1/4}$. Introduce the finite sets

~~~math
       E=\{i\ge1: |v_i|>a\},\qquad B=\{i\in E: |1-v_i|\le\delta\}.
~~~

Let $G$ be a finite set of positive gaps containing $E$ such that every subset $J\subseteq E\setminus B$ with $`|1-\sum_{i\in J}v_i|\le\delta`$ contains two terms at a gap in $G$. For example, use all positive differences within $`E\cup\{0\}`$. This is the [translated pattern test](../2026-12-22/disclosing-translated-patterns-once-in-a-sparse-word.md#a-bound-for-an-arbitrary-list-of-patterns) with a list of pairs. Here the cost of a pattern is measured from the entropy deficit of an arbitrary source.

**Theorem.** Suppose

~~~math
       \ln(1+|B|)=o(L),\qquad
       \ln(1+|G|)\le (\gamma+o(1))L,\qquad 0\le\gamma<1+b .
~~~

Then uniformly over the source,

~~~math
 \boxed{\displaystyle
       \mathsf H(A\mid Z)\le
          \max\left\{\frac1b,\frac{1+b}{1+b-\gamma}\right\}
                                      \mathcal D+o(rL).}              \tag{1}
~~~

In particular, if $\gamma\le1-b^2$, the coefficient is $1/b$. For the class sizes $`c_y`$ of all $r$-subsets with sum $y$ and $`\tau=\min\{b,1-\gamma/(1+b)\}`$,

~~~math
      \boxed{\displaystyle
          0\le\ln\left(\binom{n}{r}^{-1}
                         \sum_y c_y^{1+\tau}\right)=o(rL).}           \tag{2}
~~~

As in [the argument with many angular shifts](separating-the-entropy-costs-of-starts-and-offsets.md#a-fractional-moment-through-the-exponent-three-halves), take the law giving each set probability proportional to $`c_y^\tau`$ at its sum. The log in (2) equals $\tau\mathsf H(A\mid Z)-\mathcal D$. This argument needs no comparison of degree and width.

For instance, take $`\rho=H\sum_{i\ge1}v_i^4`$.

* If $\rho\le H^{1-o(1)}$, then $`|E|\le\rho/(Ha^4)\le\exp(o(L))`$. All the hypotheses hold with $\gamma=0$ for every fixed $`0<b\le1`$.
* If $\rho\le H^{(1+b^2)/2-o(1)}$ and $`\ln(1+|B|)=o(L)`$, all positive differences within $`E\cup\{0\}`$ suffice for $\gamma=1-b^2$.

## Two kinds of marked positions

Write $`X_i=\mathbf1_{\{i\in A\}}`$. At each site $i$, before seeing $`X_i`$ in **decreasing** order, compute

~~~math
   D_i=\mathbf1_{\{\exists k\in A:\ k-i\in G\}},\qquad
   W_i=\sum_{k\in A:\ k>i,\ k-i\notin E} v_{k-i}^2.
~~~

Mark the occupied positions with $`D_i=1`$ in a set $`M_1`$. Mark those with $`D_i=0`$ and $`W_i\ge a`$ in $`M_2`$. Write $`m_j=|M_j|`$. We claim

~~~math
     (1+b-\gamma)L\,\mathbb E m_1+bL\,\mathbb E m_2
                                 \le \mathcal D+o(rL).                \tag{3}
~~~

Use the product law of independent Bernoulli bits of mean $t=r/n=H e^{-d}$ as reference. Its relative entropy cost under the actual law equals $\mathcal D+O(r)$, by $\ln\binom{n}{r}=r\ln(1/t)+O(r)$. The two classes of tests are disjoint and predictable in decreasing order. With

~~~math
          u_1=\ln(1/(t(1+|G|))),\qquad u_2=\ln(aH/t)
~~~

the conditional log exponential moment for counting an occupied site at price $`u_j`$ is at most $`te^{u_j}`$ whenever its test is active, since $`1+t(e^{u_j}-1)\le\exp(te^{u_j})`$. Subtract this compensation at each active test and iterate under the reference law. Under the actual law

~~~math
             \sum_i D_i\le r|G|,\qquad
             \#\{i: W_i\ge a\}\ll r/(aH).
~~~

Indeed each occurrence contributes $O(1/H)$ to the sum of the $`W_i`$. Thus the total expected compensation is $O(r)$. Apply the relative entropy inequality to the compensated exponential. Using $`u_1\ge (1+b-\gamma)L-o(L)`$ and $`u_2=bL+o(L)`$ proves (3).

## Disclosing the marks

Reveal $`M_1`$ in full. This costs at most

~~~math
             (L+d)\mathbb E m_1+O(r)                                 \tag{4}
~~~

nats by comparison to independent Bernoulli bits of mean $t$. Sample each occupied site independently with probability $\eta=L^{-2}$, disclosing the set $R$ sampled. Its entropy is at most $r\eta\ln(\mathrm e n/(r\eta))=O(r/L)$ by the sum of marginal entropies and concavity. Use the sample to compute

~~~math
  \widehat W_i=\eta^{-1}\sum_{k\in R:\ k>i,\ k-i\notin E}v_{k-i}^2,
            \qquad T=\{i:\widehat W_i\ge a/2\}.
~~~

For each fixed word, except with probability $o(1)$ at each specified site, both implications below hold.

~~~math
           W_i\ge a\ \Longrightarrow\ i\in T,\qquad
           i\in T\ \Longrightarrow\ W_i>a/4.                          \tag{5}
~~~

Indeed $`\eta\widehat W_i`$ is a sum of independent variables bounded by $a^2$ with variance at most $`\eta a^2 W_i`$. Bernstein's inequality bounds either failure probability by $2\exp(-c\eta/a)$. Also $`\mathbb E|T|\ll r/(aH)`$ by the bound for $`\sum_i W_i`$ and Markov's inequality.

Given $R$, specify $`M_2`$ on $T$ at cost at most $`(L+o(L))\mathbb E m_2+O(r)`$ by comparison to independent bits of mean $aH$. Missed positions in $`M_2\setminus T`$ have expected number $o(r)$ by (5) at the occupied sites. Any random subset of $[0,n)$ of expected size $l=o(r)$ has entropy at most $l\ln(\mathrm e n/l)=o(rL)$, since $\ln(n/r)=O(L)$. Consequently

~~~math
                \mathsf H(M_2\mid R)\le L\mathbb E m_2+o(rL).         \tag{6}
~~~

The remaining subset $`A'=A\setminus(M_1\cup M_2)`$ is a function of the original word alone. Given that word, $R\cap A'$ is therefore still an independent sample of it. We will use this fact before conditioning on any message.

## Reading the remaining subset in increasing order

At each position $i$ write

~~~math
       U_i=\sum_{k\in A':\ k>i,\ k-i\notin E}v_{k-i},
       \qquad
       \widehat U_i=\eta^{-1}
              \sum_{k\in R\cap A':\ k>i,\ k-i\notin E} v_{k-i}.
~~~

Conditional on the original word, when $`W_i<4a`$, the variable $`\eta(\widehat U_i-U_i)`$ is a sum of independent centered terms of absolute value at most $a$, with total variance at most $4\eta a$. Hence

~~~math
       \Pr(|\widehat U_i-U_i|>\delta/3\mid A)
             \le 2\exp(-c\eta\delta^2/a)=\exp(-\omega(L)).          \tag{7}
~~~

For the scan use the higher threshold $`T'=\{i:\widehat W_i\ge2a\}`$. Estimate (5) holds also with all thresholds multiplied by four, by the same proof. Disclose a set of exceptional sites consisting of the following three sets.

* Every $i$ where $`W_i<4a`$ and $`|\widehat U_i-U_i|>\delta/3`$.
* Every $i\notin T'$ with $`W_i\ge4a`$.
* Every $i\in A'\cap T'$.

The first two sets have expected size $o(r)$ by (5), (7) and $n/r=\exp(O(L))$. The third one also has expected size $o(r)$ by (5) with the increased thresholds, since $i\in A'$ implies $`W_i<a`$. Disclose also membership in $A'$ at the exceptional sites. The total cost is $o(rL)$.

Subtract the marked terms from $Z$. During an increasing scan subtract also the already read terms of $A'$, divide by $\alpha^i$ and apply the functional. After subtracting $`\widehat U_i`$, the result is

~~~math
     Y_i=\mathbf1_{\{i\in A'\}}+U_i-\widehat U_i+
                         \sum_{k\in A':\ k-i\in E} v_{k-i}.           \tag{8}
~~~

The decoder knows $R\cap A'$ by the disclosed marks. Skip exceptional sites, using the membership information there, and skip $T'$ elsewhere, using zero. On other sites inspect the test $`|Y_i-1|\le\delta/2`$.

Every remaining occupied site passes, since $G$ contains $E$ and no two sites in $A'$ are at a gap in $G$. Indeed the earlier one would have been marked in $`M_1`$. At an empty passing site the last sum in (8) is within $\delta$ of one. Its offsets form a subset of $E$ with no pair at a gap in $G$, so one of them lies in $B$. There are at most $`r|B|`$ such empty passing sites.

For the entropy bound use a reference code for the forward scan. At each passing site use probability $`1/(2+|B|)`$ for occupancy. Use zero for a failed test, with all skipped bits determined as described. The test uses only the messages, the sum and the preceding bits. On the actual word the expected log cost is at most $`r\ln(2+|B|)+O(r)=o(rL)`$ by the bound on empty passing sites.

Together (4), (6) and the cost of the sample and exceptional sites give

~~~math
      \mathsf H(A\mid Z)\le (L+d)\mathbb E m_1+
                                    L\mathbb E m_2+o(rL).
~~~

Now (3) proves (1). The bound leaves open the cases where there are many near-one offsets or too many different gaps to pay for the marks.
