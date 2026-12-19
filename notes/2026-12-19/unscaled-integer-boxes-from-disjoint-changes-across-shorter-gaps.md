# Unscaled integer boxes from disjoint changes across shorter gaps

The [common multiplier construction](../2026-12-18/common-polynomial-multipliers-for-exact-boxes-of-shifted-powers.md) gives exact boxes after multiplication by one nonzero scalar. Here we obtain the actual powers with **no multiplier and no corrections**. We shorten the two empty intervals. Their lengths, the number of target digits and the radius of the box can still all grow. Every unit of every requested digit has its own disjoint binary realization on each side. These can be given by commuting permutations of the binary words fixed in advance.

For a converse, we bound the probability of so many changes even when one can choose from arbitrarily many disjoint masks and assign them to targets after seeing the starting words.

## The finite experiment

Take $k\to\infty$, $N=k\lceil\log_2 k\rceil^2$, a prime $p$ of bit length $k^2$ and $x\in\mathbb F_p^\times$ of order at least $k^2$. Assume distinct binary sums on $[0,k)$. Let $b=h_N/N$ with $h_N$ the entropy in nats of a fair binary sum on $N$ consecutive powers of $x$.

Choose integers $r,q\ge1$, $g\ge0$, and $m=r+g\le k$. Use target exponents $[0,r)$ and outside intervals

~~~math
                  L=[-N-g,-g),\qquad B=[r+g,r+g+N).
~~~

Before seeing any bits, fix a collection of pairs of nonempty masks, one subset of $L$ and one subset of $B$ per pair. All masks are disjoint. Draw independent fair starting words on both outside intervals. In each mask let $z$ be the starting reading and $a(z)$ its number of binary representations using that mask.

There are two tests for a mask pair to work for target $t$. In the **permutation test** fix in advance one permutation of the binary words on each mask for each possible target. On **each** of the two masks require that the permutation sends the starting word to one of reading $z+x^t$, and its inverse sends it to one of reading $z-x^t$. No counts are involved. Permutations acting on different masks commute.

In the **count test** require instead, on each of the two masks,

~~~math
              \tfrac12 a(z)\le a(z\pm x^t)\le 2a(z)
                        \qquad\text{for both signs}.
~~~

Success means that we can assign $q$ working pairs to each $t\in[0,r)$ with no reuse. The assignment can depend on the starting words.

On success both outside readings can be increased by

~~~math
                 \sum_{t=0}^{r-1} c_t x^t,\qquad
                        c_t\in[-q,q]\cap\mathbb Z
~~~

for **every** choice of the digits from the same fixed starts. Simply use $|c_t|$ assigned pairs with the requested sign. In the permutation test these are applications of the given permutations or their inverses. In the count test use any available representations. The comparisons there are local to each changed mask.

**Lower bound.** For an absolute $c_0>0$, if $mq b\le c_0$, one collection of at most $4rq$ pairs and fixed permutations satisfy, with success requiring **both** tests on the same assigned pairs,

~~~math
             \boxed{\Pr(\text{success})\ \ge\ 1-r e^{-2q}.}          \tag{1}
~~~

In this construction even the target of each pair is fixed in advance.

**Upper bound.** Suppose uniform exponential growth holds, meaning at least $\exp(c n)$ ordinary binary sums on the first $n$ powers whenever $n$ is the bit length of a sufficiently large prime and the multiplier has order at least $n$, for some fixed $c>0$. Then there are constants $q_0,c_1>0$ such that for sufficiently large $k$ and all $q\ge q_0$ **every** collection satisfies, for either test separately,

~~~math
             \boxed{\Pr(\text{success})\ \le\ e^{-c_1 r q^2}.}      \tag{2}
~~~

For (2) we need only the plus sign on the left masks, and in the count test only its lower comparison.

**Single-size criterion.** Uniform growth holds if and only if there exists **one fixed integer** $q\ge1$ such that, at $r=g=q$, the permutation test success probability is at most $1/2$ for all sufficiently large $k$, uniformly in the prime, multiplier, masks and permutations. One can even restrict to the progression masks below.

The forward implication follows by choosing $q$ large enough in (2). If growth fails the [degree reductions](../2026-12-18/approximating-a-growing-integer-box-by-common-binary-changes.md#a-growing-box-with-distinct-readings) give $b\to0$. For every fixed $q$ we then eventually have $2q^2b\le c_0$, and (1) exceeds $1/2$ since $q e^{-2q}<1/2$. This proves the converse.

The same failure sequence gives growing boxes with probability tending to one. Take $r=g=q=\lfloor\sqrt{c_0/(2b)}\rfloor$. These choices satisfy $m\le k$ since $b\ge k\ln2/N$. The same reductions ensure all $(2q+1)^r$ displacements are distinct since $qb\to0$.

## Each target as the next bit of a progression

Fix $t$ and let $\ell=\lfloor N/m\rfloor$. Reserve exactly these outside sites for it,

~~~math
               t-jm\in L,\qquad t+jm\in B,\qquad 1\le j\le\ell .
~~~

The progressions are disjoint between different targets. After division by $x^t$ each side is a progression of powers with multiplier $x^m$ or $x^{-m}$ and the target at exponent zero. On either side the entropy of the full progression is at most $h_N$ by filling missing positions.

Partition each progression independently by giving each site a uniform color among $4q$ colors. Pair the masks of equal color on the two sides. For one color on one side, let $\mu$ be its reading law at the given mask. Write $v=x^t$, and let $J(\mu)$ be the mutual information between a fresh fair bit $U$ and $Z+Uv$ where $Z$ has law $\mu$ independently.

If $H_i$ denotes the mean masked entropy at length $i$ along this progression with retention probability $u=1/(4q)$ then

~~~math
           u\,\mathbb E J(\mu)=H_{\ell+1}-H_\ell
                 \le H_\ell/\ell\le h_N/\ell\le 2mb.
~~~

The equality uses an independently masked endpoint. The increments decrease because the information about a retained endpoint cannot increase on adding independent bits at the other end. Here $\ell\ge N/(2m)$.

Let $\tau_v\mu$ be the translate of $\mu$ by $v$. Pinsker's inequality for the two conditional laws against their mixture gives

~~~math
          \mathop{\mathrm{TV}}(\mu,\tau_v\mu)^2\le 2J(\mu).
~~~

To choose the permutation, for each $z$ match as many binary words of reading $z$ as possible to distinct words of reading $z+v$. This defines a partial bijection since the destination fibers are disjoint. Complete it arbitrarily to a permutation. The fraction matched is

~~~math
       \sum_z\min(\mu(z),\mu(z+v))=1-\mathop{\mathrm{TV}}(\mu,\tau_v\mu).
~~~

The inverse covers the same fraction for the minus sign. The chance of failing at least one permutation requirement on one mask is thus at most $`2\mathop{\mathrm{TV}}(\mu,\tau_v\mu)`$.

For either sign, failure of the count comparison at $z$ with $\mu(z)>0$ implies $|\mu(z)-\mu(z\pm v)|\ge\mu(z)/2$. Its probability is at most $`4\mathop{\mathrm{TV}}(\mu,\tau_v\mu)`$. Thus by a union bound and Jensen the mean probability that one pair fails either test, counting empty masks as failures, is at most

~~~math
                   20\sqrt{2\cdot 8mq b}=80\sqrt{mq b}.
~~~

Take $c_0=2^{-18}$, so this is at most $1/4$. Fix a coloring and these permutations with expected number of working pairs at least $3q$ for this target. The pairs use disjoint bits, so their success indicators are independent for that coloring. Hoeffding's inequality bounds the probability of fewer than $q$ working pairs by $\exp(-2(2q)^2/(4q))$. Discard any pair with an empty mask, choose the colorings separately for all targets and use a union bound. This proves (1).

## How many disjoint masks can realize one power?

If the binary sums at width $N+k$ are injective then a left mask cannot realize even one plus change, as it would give a binary collision using also the target site. Otherwise the [short collision lift](../2026-12-18/the-overlap-of-two-translated-binary-count-tables.md#returning-to-one-prime-cycle) gives a nontorsion unit $\alpha$ preserving the entire binary partition at this width, including the comparisons with a single target bit. Under uniform growth the [all-prime equivalence](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md) gives $`H=\ln M(\alpha)\ge h_*>0`$ uniformly.

Shift indices to start the left interval at zero. Write $v_i$ for the real power-basis column of $\alpha^i$ and $j=N+g+t$ for the shifted target index. There exists a real linear functional $D$ with

~~~math
          Dv_j=1,\qquad
          \sum_{i\lt j,\ i\ge0}(Dv_i)^2
                     \le (e^{2H}-1)^{-1}\le K,
                   \qquad K=(e^{2h_*}-1)^{-1}.                     \tag{3}
~~~

Below the degree use independence. Otherwise put $G=\sum_{0\le i<j}v_i v_i^{\mathsf T}$ and take $D=v_j^{\mathsf T}G^{-1}/(v_j^{\mathsf T}G^{-1}v_j)$. The [one-column prediction bound](../2026-12-18/the-overlap-of-two-translated-binary-count-tables.md#the-prefix-prediction-costs) gives $v_j^{\mathsf T}G^{-1}v_j\ge e^{2H}-1$.

For each left mask $S$ use the shifted indices and let $E_S=\sum_{i\in S}(Dv_i)^2$. These numbers sum to at most $K$. Write $\pi_S$ for the probability of the permutation requirement or, separately, the lower count comparison on this mask for the plus sign. Then

~~~math
        \pi_S\le \sqrt2\exp(-1/(2E_S))
                    \le C E_S \exp(-1/(4E_S)),                       \tag{4}
~~~

with an absolute $C$ and zero bound at $E_S=0$. Indeed let $\mu$ now be the law of the binary sum $Z$ of the columns on $S$. By the lift the comparison probability is unchanged. For a permutation the mass of successful starting words of reading $z$ is at most $\min(\mu(z),\mu(z+v_j))$, by injectivity. For a successful count comparison $\mu(z)\le\sqrt{2\mu(z)\mu(z+v_j)}$. The sum of the square roots without the factor $\sqrt2$ is at most

~~~math
                  \exp(-a/2+a^2 E_S/8) \qquad (a>0).
~~~

To see this, insert opposite exponential weights in the two factors and apply Cauchy–Schwarz, using $\mathbb E\exp(\pm aD(Z-\mathbb E Z))\le\exp(a^2E_S/8)$ and $Dv_j=1$. Minimize over $a$ to get (4), using also $e^{-1/(4u)}\le 4u/\mathrm e$ for $u>0$.

Any $q$ masks of positive energy have $\sum 1/E_S\ge q^2/K$. Thus even summing over all choices of $q$ masks, their joint probability costs at most

~~~math
       \sum_{\lvert\mathcal J\rvert=q}\prod_{S\in\mathcal J}\pi_S
              \ \le\ e^{-q^2/(4K)}\frac{(CK)^q}{q!}.                 \tag{5}
~~~

Here disjointness gives independence of the events. The factorial follows by expanding $(\sum_S E_S)^q$. In particular this estimate has no factor depending on the number of masks offered.

## Assigning targets after seeing the words

For each target use its own functional in (3). In a successful assignment all chosen masks are disjoint, so for that assignment the probabilities multiply even across targets. Sum the products over possible assignments. Dropping the no-reuse restriction **in this sum of products** only increases the result. It now factors into $r$ sums of the form (5). For large enough $q$ each is at most $\exp(-q^2/(8K))$, proving (2).

The restriction in (1) is $q(r+g)b\le c_0$. In particular this procedure cannot give the original gap $g=k$, since $kb\ge k^2\ln2/N\to\infty$. A direct obstruction to the disjoint changes at the shorter gaps would already suffice for uniform growth.
