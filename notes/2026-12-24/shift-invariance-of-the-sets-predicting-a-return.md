# Shift invariance of the sets predicting a return

## One family of shifts for every predicted set

Let $\alpha$ run through nontorsion algebraic units with $H=\ln M(\alpha)\to0$. Take $s\sim H$ and $S=ns\to\infty$. For $A\subseteq[0,n)$ take independent Poisson counts of mean $\lambda s$ at its sites. At each counted occurrence at site $i$ put an independent binomial digit of parameters $`(K,1/2)`$ times $\alpha^i$. Write $`h_K(A,\lambda)`$ for the Shannon entropy in nats of the sum given the counts, averaged over the counts.

Consider any family satisfying, uniformly for fixed $t>0$ and some integers $K\to\infty$,

~~~math
           |A|=(t+o(1))n,\qquad h_K(A,1)\le tS+o(S).                  \tag{1}
~~~

This includes the [sets predicting a signed return](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#from-low-entropy-to-local-equidistribution) at minimizing inputs under failure of uniform growth. There $s$ is the full binary log count divided by $n$, and $\alpha$ is the lift at a retained width.

For each positive integer $q$ put $\beta=\alpha^q$ and $b=\ln M(\beta)$. In real $`\ell^2(\mathbb N_0)`$ let $\Pi$ project onto the span of the real and imaginary parts of the sequences of powers of the strictly contracting conjugates of $\beta$. Use the [projection identities](packing-near-minimal-masks-by-the-cost-of-gaps.md#two-costs-from-the-same-prediction)

~~~math
     v=\frac{\Pi e_0}{1-e^{-2b}},\qquad v_0=1,\qquad |v_j|\le1,
       \qquad W=\sum_{j\ge1}v_j^2=\frac1{e^{2b}-1}.
~~~

Thus $`\nu_q(j)=v_j^2/W`$ is a probability on the positive integers, independent of $A$.

**Theorem.** Uniformly in the family (1), for every fixed $q$,

~~~math
              \boxed{\displaystyle
                 \sum_{j\ge1}\nu_q(j)|A\triangle(A+qj)|=o(n).}        \tag{2}
~~~

The differences use the integer line. There is one $`Q_n\to\infty`$ such that (2) holds uniformly for $`1\le q\le Q_n`$. For each such $q$ almost all the probability is on shifts with symmetric difference $o(n)$. There are at least $(1-o(1))/(2b)$ such positive shifts since each atom is at most $1/W$, taking $`Q_n`$ sufficiently slowly that $`Q_n H\to0`$.

The hypothesis is only at mean count $s$. The key step is to prove

~~~math
                    h_K(A,\lambda)=s|A|+o(S)                         \tag{3}
~~~

for every fixed $\lambda\ge1$. Again the range can grow sufficiently slowly by diagonalization. This allows the projection estimate to approach its sharp constant even for sparse samples.

## Increasing the number of draws

For every fixed $`0<a\le1`$,

~~~math
           h_K(A,a)\ge s|A|\,a(1-\ln a)-o(S).                        \tag{4}
~~~

We give the details since the dependence on $a$ matters. For a Haar character of $\mathbb Z[\alpha]$ write

~~~math
            U=\frac1{|A|}\sum_{i\in A}
                     \left|\frac{1+\chi(\alpha^i)}2\right|^{2K}.
~~~

We have $`\ln\int\exp(H|A|U)=o(S)`$ by the [moment estimate (16)](predicting-the-positions-of-a-return-from-a-fraction-of-its-draws.md#an-exponential-moment-on-independent-coefficient-vectors) for single powers. In this case no degree hypothesis is needed. Indeed first replace $K$ by a smaller fixed $`K_0`$. The summands are convex combinations of one with weight $`d_{K_0}=4^{-K_0}\binom{2K_0}{K_0}`$ and positive cosine harmonics. For fixed $`0<\theta<1`$ use convexity of the log integral of the exponential and invariance of Haar measure under positive integer powers of the character. The [subcritical estimate (1)](a-power-saving-and-local-ratios-for-equal-subset-sums.md#a-uniform-bound-for-every-unit) gives

~~~math
          \ln\int\exp(\theta H|A|U)
               \le (\theta d_{K_0}+o(1))H|A|.
~~~

Use $U\le1$ to restore the remaining $1-\theta$, then let $`K_0`$ tend to infinity and $\theta$ to one.

Given the total count $r$, the positions are independent uniform draws from $A$. The mean collision probability of the sum given the positions is $\int U^r$ by character orthogonality. Shannon entropy dominates negative log collision probability, so Jensen gives the lower bound $-\ln\int U^r$ in expectation. With probability tending to one $`r=(a+o(1))s|A|`$. On these counts,

~~~math
          \ln\int U^r
            \le r\left(\ln\frac{r}{H|A|}-1\right)
                            +\ln\int\exp(H|A|U)
            = -s|A|\,a(1-\ln a)+o(S)
~~~

by maximizing $`z^r e^{-H|A|z}`$. Dropping the other counts proves (4).

For fixed $K,A$ the function $`h_K(A,\cdot)`$ is nondecreasing and concave. In fact adding independent Poisson counts of a fixed intensity contributes a sum $X$ to the previous sum $Y$. At fixed counts the gain is $I(X;X+Y)$, which cannot increase when adding further independent noise to $Y$. Coupling intensities by independent increments and averaging proves decreasing increments. Continuity follows since an extra occurrence costs at most $\ln(K+1)$.

For $\lambda>1$ compare the secant slope from $1$ to $\lambda$ with the slope from $1-\delta$ to $1$, where $`0<\delta<1`$. By (1) and (4),

~~~math
    0\le \frac{h_K(A,\lambda)-h_K(A,1)}{(\lambda-1)s|A|}
       \le\frac{1-(1-\delta)(1-\ln(1-\delta))}{\delta}+o_\delta(1).
~~~

The right side tends to zero when $\delta$ goes to zero after the sequence limit. This proves (3).

## Testing the rows of a power

Fix $q$. Write $e=[\mathbb Q(\alpha):\mathbb Q(\beta)]$, so $b=qH/e$ by counting embeddings. Any $e$ consecutive powers of $\alpha$ are independent over $\mathbb Q(\beta)$, and replacing their exponents by congruent ones modulo $q$ preserves this. In particular $e\le q$.

Fix $\lambda\ge1$. Retain each site of $A$ independently with probability $p=1-e^{-\lambda s}$ to get $R$, using the event of a positive Poisson count. At retained sites keep just one fair bit from the binomial digits. At fixed counts the other bits are independent, so the expected entropy of this fair sum is at most $`h_K(A,\lambda)`$. For any $e$ consecutive residues modulo $q$ we may discard all other sites. The sum on those rows determines the individual row sums by the independence over $\mathbb Q(\beta)$. Their entropies therefore add. Averaging over the $q$ choices of the first residue charges each row with factor $e/q$.

On one row take out its common power of $\alpha$ and use the [Gaussian bound for binary collisions](packing-near-minimal-masks-by-the-cost-of-gaps.md#two-costs-from-the-same-prediction) at $\beta$. At fixed $R$ the row entropy is at least the sum over its retained positions $i$ of

~~~math
           f(Z_i),\qquad Z_i=\sum_{j\ge1:\ i+qj\in R}v_j^2,
      \qquad f(z)=\ln\frac{J(\pi^2 z)}{J(\pi^2(z+1))},\qquad
                   J(w)=\int_{-1/2}^{1/2}e^{-w y^2}\,dy .
~~~

There is an absolute $C$ with $f(z)\ge1/(2(C+z))$ on $z\ge0$. Indeed extending the integral to the real line with an exponentially small tail gives $f(z)=\frac12\ln(1+1/z)+O(e^{-c z})$ as $z\to\infty$. On every compact interval use positivity and continuity.

The variable $`Z_i`$ is independent of retention of $i$. Put

~~~math
          \theta_A=\sum_{j\ge1}\nu_q(j)
                        \frac{|A\cap(A-qj)|}{|A|}.
~~~

The average over $i\in A$ of $`\mathbb E Z_i`$ is $`pW\theta_A`$. By Jensen over the random sites and over $i$, the combined row estimates give

~~~math
         h_K(A,\lambda)
             \ge \frac{e}{q}\frac{p|A|}{2(C+pW\theta_A)} .
~~~

Consequently by (3),

~~~math
       \theta_A\ge
              \frac{e}{2qWs}(1-o(1))-\frac{C}{pW}
              =1-\frac{2Cq}{\lambda e}+o_{q,\lambda}(1).
~~~

Let $\lambda$ tend to infinity after the sequence limit. Since $1\le e\le q$ and $`\theta_A\le1`$, this proves (2) by the identity $`|A\triangle(A+qj)|=2|A|-2|A\cap(A-qj)|`$. All estimates are uniform over (1). Taking increasing finite lists of powers and intensities gives the simultaneous statements.

This restricts the possible positions in a return. It leaves the uniform positive growth bound open.
