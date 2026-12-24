# Keeping all the random rows by reoptimizing after each deletion

## An entire random sample

Let $p$ be an odd $n$-bit prime, let $x$ have order at least $n$ modulo $p$, and put $L=\ln\ln n$. Use natural logs and take

~~~math
        \exp(10^4 L^2)\le Q\le n/2 .
~~~

For a stride $q$, a row is the set of positions in $[0,n)$ with a given residue modulo $q$. For a set $J$ of positions write $`S_J(y)`$ for the log number of distinct sums of the powers $y^i$, $i\in J$, with independent binary digits.

**Theorem.** Except for $O(\ln n/\ln Q)$ primes $q\in[Q,2Q]$, choose

~~~math
                    m=\lfloor q^{1/(300L)}\rfloor
~~~

distinct rows uniformly. With probability $1-O(q^{-1/(1200L)})$, **every** nonempty subset $J$ of their union satisfies

~~~math
                  S_J(x)\ge (\ln2/68)|J|.                              \tag{1}
~~~

If $`S_{[0,n)}(x)=o(n)`$, the right side can be replaced by $`(\ln2-o(1))|J|`$. Under the [extra hypotheses for exact injectivity](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#exact-injectivity-at-slow-inputs), for any fixed $C\ge1$ all readings with digits in $[0,\lfloor n^C\rfloor]$ on the entire random sample are distinct with the same probability bound.

The [symmetric power estimate (1)](symmetric-powers-of-the-relations-between-residue-classes.md#many-rows-with-independent-choices) retains a positive fraction at this sample size. Here we keep every sampled row. For $Q=\sqrt n$ the number of rows grows faster than every fixed power of $\ln n$. Their proportion of all rows still tends to zero, so the uniform positive growth rate for the full word remains open.

## The formal rank on the active labels

First work at any nontorsion algebraic unit $\alpha$ with

~~~math
             \beta=\alpha^q,\qquad b=\ln M(\beta)\gg q e^{-3L},
~~~

where $M(\beta)$ denotes Mahler measure. Fix $1\le u\ll\ln n$. For each set $A$ of row labels let $`\Lambda_A`$ be the lattice of integer relations at $\alpha$ supported on its sites. Minimize the log covolume of a sublattice of $`\Lambda_A`$ plus $u$ times its codimension in the site space, taking greatest rank in ties. Write $`D_A`$ for this optimizer. Group each vector by row into polynomials in $T$, with $T$ representing a shift by $q$. Let $j(A)$ be the rank over $\mathbb Q(T)$ of the resulting vectors. Call a label active when its coordinate is nonzero somewhere in these vectors.

If $A'\subseteq A$, then $`D_{A'}\subseteq D_A`$ by [inclusion of optimizers](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), using zero padding. Equivalently, in the common ambient space apply the submodular volume inequality to the two optimizers. Their intersection is admissible on $A'$ and their sum on $A$, so both are optimal there and the greatest rank on $A$ gives inclusion. In particular deleting **any active label** decreases $j(A)$ by at least one, since the new formal space lies in the coordinate kernel of the old one. Also $`D_A`$ equals the optimizer on the active labels after zero padding. It is already supported there and the inactive sites add a constant to the cost for every trial on the active labels.

Set

~~~math
     M_0=\lfloor q^{1/(200L)}\rfloor,\qquad
     k=\lceil 50L\rceil,\qquad K=\lceil e^{8L}\rceil .
~~~

Choose a uniform set $`A_0`$ of $`M_0`$ labels. With probability $1-O(q^{-1/3})$ no nonzero integer combination of at most $2k$ of these labels with coefficients of magnitude at most $K$ vanishes modulo $q$. Indeed sample an ordered list without replacement. Any fixed combination vanishes with probability at most $`1/(q-M_0+1)`$ by exposing a label with nonzero coefficient last, since $`K<q`$. The number of combinations is at most

~~~math
        (2k+1)(2KM_0)^{2k}
             \le \exp\big((1/2+o(1))\ln q+(800+o(1))L^2\big)
             \le q^{2/3} .
~~~

Assume this event from now on. We claim simultaneously for every $`A\subseteq A_0`$, writing $h$ for its number of active labels, that

~~~math
                   j=j(A)\ge2\quad\Longrightarrow\quad h\ge4j .       \tag{2}
~~~

For the proof, let $E$ be the active set and put $r=h-j$. We have $b>ju$ since $`j\le M_0`$. By the [determinant estimate (2)](symmetric-powers-of-the-relations-between-residue-classes.md#a-determinant-bound), $r\ge1$. For a positive integer $t$ let

~~~math
                         N_a=\binom{a+t-1}{t}.
~~~

For $h\ge k$ take $t=k$, and for $`h<k`$ take $t=K$. Then $`|tE|=N_h`$ in both cases. An equality between sums from two different multiplicity vectors would give a forbidden combination on at most $2k$ labels in the first case and at most $h$ in the second. At most $`O(q\ln q/N_h)`$ translates of $tE$ cover the cycle, since each new translate can cover at least a fraction $`N_h/q`$ of the remainder by averaging. Thus the same determinant estimate applied on $E$ gives

~~~math
 \frac bq\ll
       (\ln q)\frac{N_r}{N_h}
          \left(\frac{t j u}{r}+\ln(t!)+u+\ln q\right)
                  +\frac{j(u+\ln q)}q .                              \tag{3}
~~~

The last term is $o(e^{-3L})$. If $`h<k`$ and $j\ge2$, then

~~~math
                 \frac{N_r}{N_h}
                  =\prod_{i=r}^{h-1}\frac{i}{i+t}
                  \le(k/K)^2 .
~~~

Since $\ln q\le e^L$, the first term of (3) is at most $\exp((-6+o(1))L)$, a contradiction. For $h\ge k$ we instead get

~~~math
  e^{-3L}\ll e^{(2+o(1))L}\frac h r\frac{N_r}{N_h}
       =e^{(2+o(1))L}\prod_{i=1}^{k-1}\left(1-\frac{j}{h+i}\right)
       \le e^{(2+o(1))L}\exp\left(-\frac{(k-1)j}{h+k}\right).
~~~

Hence $j/h\le 1/5+o(1)$, proving (2).

## Sampling down to rank at most one

Starting at $`A_0`$, repeatedly delete one uniformly random remaining label and recompute the optimizer. Let $`J_v`$ denote the formal rank when $v$ labels remain and set $`Y_v=(J_v-1)_+`$. Given the remaining set at size $v$, if $`J_v\ge2`$ then at least $`4J_v`$ labels decrease the rank when deleted, by (2). In all other cases $`Y_v`$ stays zero. Consequently

~~~math
                 \mathbb E(Y_{v-1}\mid A_v)\le(1-4/v)Y_v
                       \qquad(2m\lt v\le M_0),
~~~

where $`A_v`$ denotes the remaining set, conditional on the initial good event. Iterating from $`Y_{M_0}\le M_0`$ gives

~~~math
            \mathbb E Y_{2m}\ll M_0(2m/M_0)^4\ll q^{-1/(600L)} .
~~~

Removing the conditioning adds at most $O(q^{-1/3})$ to the probability of rank at least two. The unconditioned remaining set is uniform.

Now take two independent uniform $m$-sets. They intersect with probability at most $m^2/q$. If disjoint, their union is uniform of size $2m$. If both optimizers have positive formal rank, their two nonzero vectors on disjoint labels remain in the optimizer of the union and are formally independent. Hence for a uniform $m$-set $A$,

~~~math
                 \Pr(j(A)>0)^2\ll q^{-1/(600L)}+m^2/q .
~~~

This proves the claimed probability bound for $`D_A=0`$.

## Returning to the prime field

Use the [common lift and exceptional strides](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#returning-to-the-prime-cycle). If (1) already holds on all masks we need no lift for (1). Otherwise there is a nontorsion unit $\alpha$ with $`S_J(x)\ge S_J(\alpha)-\epsilon |J|`$ on every mask, with $\epsilon\le0.000006$ tending to zero when the minimum rate tends to zero. Outside the stated exceptional set it has $b=q\ln M(\alpha)\gg q e^{-3L}$.

Take $u=(C+1)\ln n$ with $C\ge1$ fixed. When $`D_A=0`$ every nonzero relation on the selected sites has Euclidean norm at least $e^u$, by testing its rank-one span. All digit differences have norm at most $n^{C+1/2}$. This proves full injectivity at $\alpha$, giving both binary growth statements by the mask comparison. Under the extra hypotheses use the [reducing unit and norm test](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#exact-injectivity-at-slow-inputs) instead. Then every modular digit collision lifts to that unit and the same argument gives the last assertion.

## A vanishing loss on polynomially many random rows

There is a larger range if a small loss of rows is allowed. Fix $\rho>0$ and take $n^\rho\le Q\le n/2$, with the same exceptional prime count. For every fixed

~~~math
                 0<\theta<1/4,\qquad m=\lfloor q^\theta\rfloor ,
~~~

with probability $1-O(\exp(-c\sqrt L))$ we can retain at least a fraction $1-O(\exp(-c\sqrt L))$ of the $m$ sampled rows so that (1) holds on **all** subsets of the retained rows. For a slow full word the rate on these subsets is again $\ln2-o(1)$. Under the extra hypotheses for polynomial-size digit injectivity, we obtain that conclusion on the retained rows for every fixed $`0<\theta<1/5`$. Here $c>0$ can depend on the fixed parameters.

Use $t=4$ and $u=\sqrt L$ for the binary result, or $t=5$ and $u=(C+1)\ln n$ for the larger alphabet. For the units used above the [cubic lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and bounded-degree finiteness give

~~~math
                       b/q\gg L^3 e^{-3L}
~~~

since powering preserves degree at the chosen primes. Choose fixed $`\beta_0,\gamma`$ with

~~~math
        0<\gamma<\theta<\beta_0<1/t,
                    \qquad 2t\beta_0-1\lt t\gamma .
~~~

This is possible by taking both new exponents close to $\theta$. Start the deletion experiment at $`M_0=\lfloor q^{\beta_0}\rfloor`$. Among the degree-$`t`$ multiplicity vectors on these labels the expected number of ordered equal sums from distinct vectors is $`O(M_0^{2t}/q)`$, by conditioning on a label with nonzero coefficient in the difference. With failure probability $`O(q^{-c_0})`$ for some $`c_0>0`$, this count is at most $q^{t\gamma}/(2t!)$. It follows simultaneously for all subsets $E$ of the initial labels with $`h=|E|\ge q^\gamma`$ that $`|tE|\ge N_h/2`$, since each repetition after the first uses at least one such ordered coincidence.

At every stage with formal rank $j>q^\gamma$, apply the determinant bound on the active set $E$. In this paragraph write $r=h-j\ge1$ as before. Use $`\lceil 16L q/N_h\rceil`$ translates of $tE$ to cover all but at most $q e^{-8L}$ labels. Their number is $`O_t(Lq/N_h)`$ since $`N_h=O_t(M_0^t)=o(q)`$. The additive term involving $j$ and the uncovered labels costs $o(b)$. Thus

~~~math
     L^3 e^{-3L}\ll_t L\frac{N_r}{N_h}
                      \left(\frac{h u}{r}+\ln n\right)
        \ll_t L\left(u(r/h)^{t-1}+e^L(r/h)^t\right).
~~~

For both choices of $t,u$ this forces $r/h\gg\sqrt L e^{-L}$. Consequently at least $`(1+c_1\sqrt L e^{-L})j`$ labels decrease the rank on deletion, with $`c_1>0`$ fixed.

Set $`Y_v=(J_v-\lceil q^\gamma\rceil)_+`$ and keep the conditioning on the initial good event. The same one-step argument gives

~~~math
  \frac{\mathbb E Y_m}{m}
       \ll (m/M_0)^{c_1\sqrt L e^{-L}}
       \le O(\exp(-c_2\sqrt L))
~~~

with $`c_2>0`$, using $\ln q\ge\rho e^L$. The omitted rank cutoff costs $O(q^{\gamma-\theta})$ after division by $m$. Markov's inequality and removal of the conditioning show that $`J_m/m\ll\exp(-c\sqrt L)`$ with the stated probability. Remove the $`J_m`$ pivot labels. The [projection estimate (4)](simultaneous-binary-growth-on-many-residue-classes-of-one-stride.md#a-deterministic-inequality-for-the-row-labels) gives binary rate $\ln2-o(1)$ at the unit on all subsets of the remaining sites, and excludes relations of norm less than $e^u$ there. The same prime-field comparisons finish the proof.
