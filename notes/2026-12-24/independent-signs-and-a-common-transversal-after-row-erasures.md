# Independent signs and a common transversal after row erasures

## Binary messages

Let $\beta$ be a nontorsion algebraic unit with log Mahler measure $H>0$. Use $q$ rows of signs $`\epsilon_{ai}\in\{-1,1\}`$ and the readings of the same binary message $x$,

~~~math
                  Y_a(x)=\sum_{i=0}^{n-1}\epsilon_{ai}x_i\beta^i
                              \qquad(1\le a\le q).
~~~

We ask for one set of messages on which **every** choice of $s$ surviving rows gives distinct readings. Equivalently any two of the output vectors have Hamming distance at least $q-s+1$. A set of messages with this property is a common partial transversal of the partitions into equal readings.

Take integers $q\ge s$ with $s\to\infty$ and $sH$ in a fixed compact subinterval of $(0,\infty)$. The width $n$ is arbitrary.

**Theorem.** For some sign table there is a set $`\mathcal C\subseteq\{0,1\}^n`$ satisfying the required distance and

~~~math
      \boxed{\displaystyle
        \ln|\mathcal C|\ge n\min(sH,\ln2)
                        -O(n H/\ln s)-\ln\binom qs .}                \tag{1}
~~~

If $sH\ge\ln2+\varepsilon$ for fixed $\varepsilon>0$ the error $O(n H/\ln s)$ can be reduced to $O(n H e^{-0.18s})$. In fact if $q\le 1.03s$ in this case,

~~~math
                 \ln|\mathcal C|\ge n\ln2-O(n e^{-0.03s}) .          \tag{2}
~~~

The second result below has the extra restriction that the message set must be a subcube.

To see the scale of (1), write $D$ for the degree of $\beta$. For every sign table,

~~~math
                \ln|\mathcal C|\le
                       \min(n\ln2,\ s(nH+D\ln(20n))) .               \tag{3}
~~~

Indeed each row has at most $\exp(nH+D\ln(20n))$ values by the [conjugate box bound](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list), since negating a term is equivalent to complementing that bit up to translation. If $sH\le\ln2$, $\ln\binom qs=o(nH)$ and $sD\ln(20n)=o(nH)$, the size guaranteed by (1) therefore forces distance **exactly** $q-s+1$. Any larger distance would allow $s-1$ surviving rows in (3). In particular one can take $s=\lfloor\ln(2)/H\rfloor$ with $q=O(s)$ and arbitrarily long widths. The rate loss from the $s$-row volume bound is then $o(H)$.

**A common subcube.** If $sH\ge\ln3+\varepsilon$ and $q\le 1.03s$, there is a sign table and a single set $I$ of positions with

~~~math
                        |[0,n)\setminus I|\le n e^{-0.03 s}          \tag{4}
~~~

for all sufficiently large $s$, such that the distance requirement holds on the entire subcube supported in $I$. The erased rows can be chosen after the positions have been fixed. In both (2) and (4) a table of independent fair signs works with probability tending to one. When $`n e^{-0.03s}<1`$, (4) gives every message with no deletions.

These results transfer to prime reductions preserving signed relations on the given positions. The bounds are conditional on the small values of $H$ in the hypotheses. They do not exhibit units with $H\to0$.

## A bound for all fixed positive weights

For $U\subseteq[0,n)$ let $P(U)$ be the fraction of signings of $U$ giving zero at $\beta$, with $P(\varnothing)=1$. Set

~~~math
           Z_{s,n}(\tau)=\sum_U\tau^{|U|}P(U)^s.
~~~

For any bounded $\tau\ge0$ and $sH$ as above,

~~~math
      \frac1n\ln Z_{s,n}(\tau)
          \le (\ln(1+\tau)-sH)_+ +O(H/\ln s).
~~~

Moreover, for any fixed gap $\varepsilon'>0$,

~~~math
       \ln(1+\tau)\le sH-\varepsilon'
           \quad\Longrightarrow\quad
       \frac1n\ln Z_{s,n}(\tau)\le H e^{-0.18s}                      \tag{5}
~~~

eventually. We give the details extending the [growing-signing estimate (3)](../2026-12-18/the-sparse-moment-transition-for-growing-numbers-of-signings.md#an-estimate-for-one-residue-class-at-a-time) past weight one. That estimate holds for every $\tau\ge0$, since before applying Hölder one may bound each factor in absolute value by $`1+\tau\prod_{a=1}^s|\cos(2\pi y_{ia})|`$. The remaining Gaussian comparison uses precisely these factors.

Take $`k=\lfloor(\frac12\ln s-C_0)/H\rfloor`$ with $`C_0`$ fixed and sufficiently large, $l=kH$. The cited estimate gives

~~~math
       Z_{s,n}(\tau)^{k/n}
                 \le 1+\sum_{r=1}^k \binom kr\tau^r A(r)^s ,
            \qquad A(r)\le e^{-l}\sum_{j\in\mathbb Z}
                      \exp(-\pi^2 r e^{-2l}j^2/2).
~~~

Choose $B\ge1$ with $k\tau\le B s\ln s$. We repeat the [three ranges of multiplicities](../2026-12-18/the-sparse-moment-transition-for-growing-numbers-of-signings.md#the-three-ranges-of-multiplicities).

* For $`1\le r<\sqrt s`$ the bound at $r=1$ is at most $e^{-1/5}$ eventually by Poisson summation. The total contribution is at most $`\exp(-s/5+O_B(\sqrt s\ln s))`$.
* For $`\sqrt s\le r<\delta s\ln s`$, comparison with the Gaussian integral gives $A(r)\le e^{-l}+\sqrt{2/(\pi r)}\ll s^{-1/4}$. For fixed $\delta>0$ small enough that $`\delta(1+\ln(B/\delta))<1/10`$, the sum of the binomial weights in this range is at most $\exp(s\ln(s)/10)$. Indeed sum $(B s\ln s)^r/r!$ after inserting $(\delta/B)^r$ and compensate at the upper endpoint. The contribution including $A(r)^s$ is at most $\exp(-0.15s\ln s+O(s))$.
* Above that range choose $`C_0`$ large enough depending on $\delta$ so the Gaussian sum is at most $1+s^{-4}$. The contribution is at most $\exp(k(\ln(1+\tau)-sH)+s^{-3})$.

Taking logarithms proves both bounds, since $1/k=O(H/\ln s)$ and $k/s\to\infty$.

## Choosing the messages after the signs

Choose all signs independently and uniformly. For a fixed set $F$ of $s$ rows let $`C_F`$ count ordered pairs of messages agreeing on these rows. Then

~~~math
                    \mathbb E C_F=2^n Z_{s,n}(1).
~~~

Indeed choose the first message and the set $U$ on which the second differs. On one row the difference has independent fair signs on $U$. The row events are independent.

For a fixed table form a graph on all messages, joining distinct messages if they agree on **some** $s$ rows. The average degree $d$ satisfies

~~~math
              \mathbb E d\le\binom qs(Z_{s,n}(1)-1).
~~~

A graph on $2^n$ vertices has an independent set of size at least $2^n/(1+d)$ by choosing vertices earlier than all their neighbors in a random ordering and averaging the reciprocal closed degrees. Take a table with $d$ at most the displayed bound. Inequality (1) and its first refinement follow using $1+\binom qs(Z-1)\le \binom qs Z$.

For (2) retain the subtraction of one. Put $x=nH e^{-0.18s}$. Then

~~~math
                  \mathbb E d\le\binom qs(e^x-1).
~~~

By Markov, except with probability $e^{-0.005 s}$ we can bound $d$ by $e^{0.005s}$ times this right side. Use $1+B(e^x-1)\le e^{Bx}$ for $B\ge1$, and

~~~math
          \ln\binom qs\le 0.03s\ln(\mathrm e\cdot1.03/0.03)<0.14s
                             \qquad(q\le1.03s).
~~~

This proves (2).

## Choosing positions instead of individual messages

For a fixed surviving set $F$, a signed relation means a nonempty support with a choice of signs on it giving zero on every row in $F$ after multiplying by the entries of the sign table. Use a fixed $\zeta>1$ so close to one that $`\ln(1+2\zeta)<\ln 3+\varepsilon/2`$. Let $`V_F`$ be one plus the sum of $`\zeta^{|U|}`$ over all such signed relations, counting each orientation. Then

~~~math
                  \mathbb E V_F=Z_{s,n}(2\zeta).
~~~

Take any maximal family of these relations with disjoint supports. Write $`M_F`$ for the union of those supports. Adding all relations in this family gives one signed relation when the union is nonempty. Thus $`\zeta^{|M_F|}\le V_F`$. Every signed relation on $F$ meets $`M_F`$ by maximality. Using Jensen and (5),

~~~math
   \mathbb E\left|\bigcup_F M_F\right|
       \le\sum_F \frac{\ln\mathbb E V_F}{\ln\zeta}
       \le\binom qs\,\frac{nH e^{-0.18s}}{\ln\zeta} .
~~~

Markov's inequality and the same binomial estimate give (4) for the complement of this union with probability tending to one. Indeed any pair of distinct binary messages on the remaining sites agreeing on $s$ rows would give a signed relation on those rows.

The distinction between the two counts is the factor $`2^{|U|}`$. Once an initial binary message is specified, only one orientation can arise on each difference set. A subcube permits every orientation. The proof does not give (4) at the threshold $\ln2$.
