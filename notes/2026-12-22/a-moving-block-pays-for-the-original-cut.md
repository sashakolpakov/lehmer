# A moving block pays for the original cut

We prove that the [lower bound for entropy across a cut](the-entropy-across-a-cut-when-one-translation-is-hard-to-detect.md#a-constraint-on-the-intermediate-sum) holds with the cut, the endpoint and the tested translation **all on the same word**. The change is to slide a partially thinned block towards the start. We also obtain a bound on typical fibers of the original word.

Take $`y_i=T^iy_0`$ for an automorphism of an abelian group and $`y_0\ne0`$. Let $`0<q<1`$ be the retention rate, with independent masks and independent fair bits at retained sites. Use $`1\le j<n`$ and $a=n-j$. Write $`e=e_n`$ for the uncertainty in bits of a forced bit at zero with the mask and sum observed, using noise at $[1,n)$. Put $`d_j`$ equal to the expected variation distance of the conditional law of this noise sum from its translate by $`y_j`$. In particular site $j$ can be retained in the noise.

On the full $[0,n)$ take an ordinary rate-$`q`$ mask $M$ including site zero among the eligible sites. Let $X$ be the sum on $[0,j)$ and $Y$ the full sum. Write

~~~math
       \mathcal I=-\log_2\Pr(X\mid M,Y),\qquad
       J=\mathbb E\mathcal I=G_j+G_a-G_n,
~~~

evaluating the conditional mass at the sampled value. Here $`G_l`$ is the entropy in bits of the sum given the mask on $l$ consecutive sites. The identity follows from the independence of the two parts given $M$.

## Results on a single interval

For $e\le1/8$ we have

~~~math
    \boxed{\displaystyle
        d_j\ge \frac{9(1-q)}{64}
                   \exp\left(-\frac{32eJ}{1-q}\right).}              \tag{1}
~~~

If $`q+e+d_j\to0`$, put $`L=\ln(1/d_j)`$. Then

~~~math
   \boxed{\displaystyle
       e J\ge(1/2-o(1))L,\qquad
       \liminf\Pr\left(\mathcal I\ge \frac{\delta L}{16e}\right)
                         \ge 1-\delta\quad(0<\delta<1).}             \tag{2}
~~~

In particular, on a set of masks and totals of probability at least $1-2\delta-o(1)$ there are at least $2^{\delta L/(16e)-1}$ distinct possible partial sums at the cut. On those fibers at least half the conditional mass lies on atoms of mass at most $2^{-\delta L/(16e)}$. The distinction between partial sums and words matters when many partial words already have the same value.

## A moving block

Fix $`0<\lambda\le1`$ and $v=q(1-\lambda)$. At step $s$ for $0\le s\le j$, use the same window of $n$ sites, with rate $v$ on $[j-s,j)$ and $q$ elsewhere. Call its mean entropy across the cut $`J_s`$, so $`J_0=J`$. Write $`U_s`$ for the entropy of a bit forced at $j$ with noise at all other sites at the rates of step $s$. We claim

~~~math
        J_s-J_{s+1}\ \ge\ q\lambda U_s-qe
                      \qquad(0\le s\lt j).                             \tag{3}
~~~

For any interval with specified rates define the deficit to be the conditional entropy of its sampled bits given their sum and the mask. Then $`J_s`$ is the full deficit minus the deficits of the two parts. Change the rate at $j$ to $v$, remove site zero, and append a site of rate $q$ after the last. Translating the resulting list down by one gives step $s+1$.

The full deficit first drops by $`q\lambda U_s`$. Removing zero then costs the deficit another $q$ times the conditional entropy of its bit when forced. Appending the new site adds at most $qe$, by monotonicity under adding noise and equality of the endpoint entropies at common rate. For the left part, append site $j$ at rate $v$ and remove zero. The first change can only increase this deficit, and the second decrease is at most that for removing zero from the full list since it has less noise. The right deficit is unchanged in mean. This proves (3).

In particular for any $1\le t\le j$,

~~~math
      J\ge q\lambda\sum_{s=0}^{t-1}U_s-qte,                           \tag{4}
~~~

since $`J_t\ge0`$. In fact (3) works also with a different $\lambda$ at each step if the earlier changes of rate move along with the block.

## Charging the changed masks

Under the ordinary forced experiment the mean variation at $j$ is at most $`d_j/(1-q)`$, by conditioning on omission of $j$ in the original noise and adding noise at zero. Pass to step $s$ by multiplying by the mask density

~~~math
           W_s=(v/q)^K\big((1-v)/(1-q)\big)^{s-K},
~~~

where $K$ counts the retained sites in the changed block and $0^0=1$. The information $`1-U_s`$ is at most the mean variation by the entropy chord. Cauchy–Schwarz and the product second moment therefore give

~~~math
    1-U_s\ \le
       \ \sqrt{\frac{d_j}{1-q}
                \exp\left(\frac{sq\lambda^2}{1-q}\right)}.           \tag{5}
~~~

If $J\ge jqe$, (1) follows from the [geometric bound](geometric-thinning-at-a-single-translation.md#one-index-on-the-original-word). Otherwise $e>0$. Take $t=\max(1,\lceil J/(qe)\rceil)$ and $\lambda=4e$. By (4) the average of $`U_s`$ through $s=t-1$ is at most $1/2$, and $s\le J/(qe)$. This gives (1) with prefactor $(1-q)/4$ and constant $16$ inside the exponent in this case.

For (2) we have $L\to\infty$ and $e>0$ eventually. Also $jq e^2\ge(2-o(1))L$ by the [exact count on one side](the-exact-count-on-one-side-of-a-forced-bit.md#what-this-excludes). For fixed $`0<\epsilon<1/2`$ take

~~~math
      t=\left\lfloor \frac{L}{2qe^2}\right\rfloor,\qquad
      \lambda=2(1-\epsilon)e .
~~~

Under the changed mask law, $`K\sim\mathop{\mathrm{Bin}}(s,v)`$. Uniformly for $`s<t`$,

~~~math
 \begin{aligned}
    \mathbb E_v\ln W_s
       &=s\left(v\ln(v/q)+(1-v)\ln((1-v)/(1-q))\right)
       \\ &\le ((1-\epsilon)^2+o(1))L,
   \\ \mathop{\mathrm{Var}}_v\ln W_s
       &=sv(1-v)\left(\ln\frac{v(1-q)}{q(1-v)}\right)^2
          =O(L).
 \end{aligned}
~~~

The estimate on the mean follows by Taylor expansion, with main term $sq\lambda^2/(2(1-q))$. Except on a set of changed probability $o(1)$, $`\ln W_s\le(1-\epsilon)L`$ by Chebyshev. The expected variation on the remainder is at most $\exp(-\epsilon L)/(1-q)$. Thus $`U_s=1-o(1)`$ uniformly. Apply (4) and send $\epsilon$ to zero to prove the first part of (2).

## Following one sampled word

Couple the steps by the shift just described. At each step independently mark the site at $j$ red with probability $\lambda$ if it is present, erase it if red, remove zero and append a fresh site at rate $q$ with fresh independent bit if present. Keep all surviving bits. In actual coordinates the sites tested for red are $j,j+1,\ldots,j+t-1$, distinct and still untested when reached. Their flags and colors are independent across these indices with probability $q\lambda$ of red.

On each current interval or subinterval define the realized deficit to be the base-two log number of words giving its sampled sum on the fixed mask. Its mean is the corresponding deficit above. Removing one retained site lowers the realized deficit by exactly the negative log posterior probability of its actual bit given that sum and mask. This follows by taking a ratio of counts. On an absent site take the cost to be zero. The full realized deficit minus the two partial ones is the realized information $`\mathcal I_s`$ at that cut, since the numbers of completions for a pair of partial sums multiply.

Let $`A_s`$ be the cost of erasing a red site from the full word, zero otherwise. In the identity for $`\mathcal I_s-\mathcal I_{s+1}`$ keep $`A_s`$ and the three negative terms, dropping the other nonnegative terms. In detail the negative terms are the costs of

* appending the new last site to the full word after removal of zero,
* removing zero from the left part after appending site $j$ at its reduced rate,
* removing $j$ from the old right part.

For an addition, take the cost of undoing it. Each of these positions is an endpoint in a word of length at most $n$, with all other rates at most $q$. Hence each cost has mean at most $qe$. The terms for removing zero from the full word, appending to the left part and appending to the right part have positive sign. Thus for a nonnegative random variable $D$,

~~~math
        \mathcal I=\mathcal I_0\ge \sum_{s\lt t}A_s-D,\qquad
                         \mathbb E D\le3qte,                         \tag{6}
~~~

using $`\mathcal I_t\ge0`$. No independence between the costs is assumed.

Fix $`0<\delta<1`$ and take

~~~math
         t=\left\lfloor\frac{\delta^2 L}{64qe^2}\right\rfloor,
                    \qquad \lambda=8e/\delta .
~~~

Now $`K_*=tq\lambda\sim\delta L/(8e)`$ diverges. The likelihood argument above again gives $`U_s=1-o(1)`$ uniformly, since $tq\lambda^2/2\le L/2$. Given red, the mean absolute posterior bias for this site tends to zero by the same variation estimate. The expected absolute deviation of its cost from one bit tends to zero too. Indeed at posterior probabilities $p,1-p$ the conditional expectation of that deviation is

~~~math
         p|1+\log_2 p|+(1-p)|1+\log_2(1-p)|,
~~~

a bounded continuous function vanishing at $p=1/2$ with endpoint conventions by continuity. The red choice is independent of the bit and observation conditional on inclusion. Therefore the sum of $`A_s`$ differs from the number of red sites by $`o(K_*)`$ in mean absolute deviation. The latter count is binomial with mean $`K_*`$. By (6) and Markov,

~~~math
               \Pr(D>3K_*/8)\le 8e/\lambda=\delta .
~~~

Consequently $`\mathcal I\ge (5/8-o(1))K_*`$ except on an event of probability at most $\delta+o(1)$, proving the second part of (2).

For units, the [determinant upper bound (9)](the-entropy-across-a-cut-when-one-translation-is-hard-to-detect.md#the-cost-at-an-algebraic-unit) now applies to $J(j,a)$ using only binary comparisons through length $n$. The determinant can still grow with degree. Controlling that growth or deriving a uniform loss in the deletion test remains open.
