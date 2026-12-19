# Binary entropy up to the size of a dissociated set

Take any finite list of steps $z_i$ in an abelian group. Let $r$ be the largest size of a set of sites with all binary sums distinct. Write $Y=\sum_i B_i z_i$ for the sum with independent fair bits and $h=\mathsf H(Y)$ in nats. Let $\Lambda$ be the lattice of integer relations on the $N$ sites. With $u=\ln\sqrt2$ put

~~~math
          B=\min_{A\subseteq\Lambda}
                ((N-\mathrm{rank}\, A)u+\ln\det A),
~~~

where we use Euclidean covolume on the span of each sublattice and $\det 0=1$.

**Theorem.** There is an absolute constant $C$ such that

~~~math
                      \boxed{|h-B|\le Cr.}                             \tag{1}
~~~

There are at most $Cr$ sites $I$ and integers $q_i\ge2$ on them such that, for independent uniform digits $X_i$ in $[0,q_i)\cap\mathbb Z$ and $V=\sum_{i\in I}X_i z_i$ independent of $Y$,

~~~math
       B-Cr\le -\ln\max_y\Pr(V=y)\le\mathsf H(V)
                    \le\mathsf H(Y+V)\le h+Cr .                       \tag{2}
~~~

For example, $N$ repetitions of the step 1 in the integers have $r=1$ and $h=\tfrac12\ln N+O(1)$ by the binomial formula and the entropy bound at fixed variance after adding a uniform variable on a unit interval.

The [upper entropy estimate (4)](the-entropy-of-a-short-block-of-larger-digits.md#a-lower-bound-on-the-negative-log-peak) gives $h\le B+Cr$ for any list. We prove the reverse estimate by assigning each site a digit size using only the prediction score from the full sum. The case $r=0$ is immediate, so take $r>0$.

## Total predictability

Let $s_i$ be the mean square of the posterior sign of bit $i$. Then

~~~math
             \boxed{\displaystyle
                \sum_i s_i=\sum_i\mathbb E\big[
                     \mathbb E[(-1)^{B_i}\mid Y]^2\big]\le Cr.}         \tag{3}
~~~

Retain each site independently with its own probability $s_i$, and expose the retained terms in increasing order of $s_i$, breaking ties arbitrarily. When a site with $s_i>0$ is retained, each of the other sites is present in the preceding sum with probability at most $s_i$. The [mask inequality (3)](a-discrete-stam-inequality-for-one-bit-prediction.md#a-mask-and-the-contribution-of-interactions) gives mean square score at least

~~~math
                 \frac{s_i}{s_i+(1-s_i)s_i}=\frac1{2-s_i}
~~~

for the bit given the mask and the sum through that site. At a retained site the mean increase in entropy of the sum, with the mask known, is precisely the mean mutual information between the bit and the sum through that site. For a fair bit with posterior sign mean $a$, the information integrand lies between $a^2/2$ and $(\ln 2)a^2$, by the series for binary entropy. Each retained site therefore gives at least $1/4$ nat in expectation.

Writing $S=\sum_i s_i$, the expected entropy is at least $S/4$. The [binary Sauer bound](../2026-12-18/what-survives-independent-hints-about-every-binary-position.md#sparse-samples-and-all-signed-relations) and Jensen bound it above by $r(1+\ln(1+S/r))$. This proves (3).

## Paying for the digits

For an independent uniform digit $X$ of size $q=2^m$ at site $i$ we have

~~~math
           \mathsf H(Y+Xz_i)-h
                       \le \tfrac23(\ln2)(q^2-1)s_i .                 \tag{4}
~~~

Indeed let $\mu$ be the law of the noise excluding bit $i$. For a fair bit at step $kz_i$ with this same noise, the score $s_{i,k}$ and the distance $D_k$ satisfy

~~~math
 \begin{aligned}
   s_{i,k}
      &=\frac12\sum_y\frac{(\mu(y)-\mu(y-kz_i))^2}
                                      {\mu(y)+\mu(y-kz_i)},
   \\ s_{i,k}&\le D_k^2:=\sum_y(\sqrt{\mu(y)}-\sqrt{\mu(y-kz_i)})^2
                                                 \le2s_{i,k},
 \end{aligned}
~~~

with zero denominators omitted. This follows by factoring the difference of squares. The triangle inequality gives $D_k\le k D_1$ for positive $k$, hence $s_{i,k}\le 2k^2 s_i$. Add the bits of $X$ successively. The entropy increase from bit $j$ is at most $(\ln2)s_{i,2^j}$ since the original bit at $i$ and earlier added bits only supply independent extra noise. Summing the geometric series proves (4). This estimate also applies with other independent digits already added.

Set $t_i=\max(s_i,r/N)$ and take $q_i$ to be the least power of two at least $\max(2,1/\sqrt{t_i})$. Then

~~~math
          \sum_i t_i\ll r,\qquad q_i^2 s_i\le4,\qquad 1/q_i^2\le t_i .
~~~

This includes sites with score zero. Thus adding these digits on any $O(r)$ sites costs $O(r)$ entropy in total.

## Rescaling the relation lattice

Process the sites in increasing order of $t_i$. Starting with an empty set $I$, accept a site if the enlarged list still has zero largest-rank minimizing lattice at threshold $u$. Write $\Lambda_J$ for the relation lattice on a set $J$. The [greedy construction (2) and (3)](one-set-of-sites-for-all-larger-alphabets.md#choosing-the-sites) gives $|I|\ll r$ and, for every rejected $i$, a relation $e_i+b_i$ supported on $i$ and the previously accepted set $J_i$. Moreover

~~~math
        \mathrm{dist}(b_i,\mathrm{span}\,K_i)\le1
~~~

for a lattice $K_i\subseteq\Lambda_{J_i}$ whose rank-$`a`$ orthogonal quotients all have covolume at most $2^a$. Here $K_i$ is the coordinate kernel in that construction at the moment of rejection.

Put $D=\mathrm{diag}(1/q_j:j\in I)$, and let $M$ be the largest-rank minimizer for $D\Lambda_I$ at threshold zero. Equivalently $M$ has least covolume among all ranks with ties broken toward larger rank. We claim

~~~math
           B\le \sum_{j\in I}\ln q_j+\ln\det M+u|I|+\tfrac12\sum_i t_i .  \tag{5}
~~~

Pad each $K_i$ with zeros on the rest of $I$. We have $D K_i\subseteq M$ since $D$ has operator norm at most $1/2$ and every positive rank sublattice of the projection of $D\Lambda_I$ perpendicular to $M$ has covolume strictly greater than one. A projected image of positive rank $a$ would have determinant at most $2^{-a}$ times that of an orthogonal quotient of $K_i$, contradicting strictness. Primitivity in $D\Lambda_I$ gives the inclusion. On the coordinates $J_i$ the operator norm of $D$ is at most $\sqrt{t_i}$ by the ordering. Hence

~~~math
              \mathrm{dist}(D b_i,\mathrm{span}\,M)^2\le t_i .
~~~

Adjoin all rows $e_i+D b_i$ to a basis of $M$ in the space scaled on $I$ alone. Projecting off $M$ and using Hadamard bounds the new covolume by $\det M\prod_{i\notin I}\sqrt{1+t_i}$. Undoing the scaling increases any volume by a factor at most $\prod_{j\in I}q_j$, by the minors formula. The resulting lattice consists of integer relations and has codimension at most $|I|$ since the added rows restrict to the identity outside $I$. This proves (5).

## Counting the largest digit fiber

For $l=|I|$ we have

~~~math
              -\ln\max_y\Pr(V=y)
                     \ge \sum_{j\in I}\ln q_j+\ln\det M-Cl .           \tag{6}
~~~

Indeed subtract a fixed word from every word in a nonempty fiber, then apply $D$. This gives distinct vectors in $L=D\Lambda_I$ of squared norm at most $l$. With $`\Theta_L(s)=\sum_{x\in L}\exp(-\|x\|^2/(2s^2))`$, the fiber size is at most $e^{l/2}\Theta_L(1)$. Write $\Gamma$ for the projection of $L$ off $M$. The [Gaussian and quotient bounds](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) and Poisson summation give

~~~math
 \begin{aligned}
    \Theta_L(1)&\le\Theta_\Gamma(1)\Theta_M(1)
        \\ &=\Theta_\Gamma(1)\,
           \frac{(2\pi)^{\mathrm{rank}\, M/2}}{\det M}
                     \Theta_{M^\vee}(1/(2\pi))
          \le e^{Cl}/\det M ,
 \end{aligned}
~~~

where $M^\vee$ is the dual in the span. Both $\Gamma$ and $M^\vee$ have every sublattice of covolume at least one, by minimization at threshold zero and duality of primitive sublattices with orthogonal quotients. Dividing the fiber bound by $\prod_{j\in I}q_j$ proves (6).

Combining (3)–(6) proves (2), and hence (1). The negative log peak in (2) refers to the selected larger digits. For the original binary sum the proof of (1) uses Shannon entropy.
