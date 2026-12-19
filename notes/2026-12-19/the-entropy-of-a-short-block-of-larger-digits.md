# The entropy of a short block of larger digits

Take the first $N$ images of a nonzero element of an abelian group under an automorphism, starting with the element itself. In particular the steps can be $1,x,\ldots,x^{N-1}$ at any nonzero multiplier of any prime cycle. Let $h$ be the entropy in nats of the sum with independent fair bits, and let $r$ be the maximum number of positions with all binary subset sums distinct.

There is a prefix of length $M\le C r$ such that for

~~~math
                q=\left\lceil\sqrt{2N/r}\right\rceil
~~~

the reading $V$ of independent uniform digits in $[0,q)\cap\mathbb Z$ on the prefix satisfies

~~~math
  \boxed{\displaystyle
       h-Cr(1+\ln(1+h/r))\le -\ln\max_y\Pr(V=y)
                    \le \mathsf H(V)\le h+C r .}                      \tag{1}
~~~

Thus if $r=o(h)$, the short reading has the full entropy up to relative error tending to zero, even for the negative log peak. The same prefix with fair bits has at most $O(r)$ nats. This conclusion applies to the actual digit counts in the group, with no requirement that the larger digits lift to an algebraic number.

The alphabet in (1) depends on $r$. We first bound the cost of adding an arbitrary such alphabet by means of the entropy increments on a random mask.

## A bound at every density

Write $h_i(v)$ for the entropy at the first $i$ positions using fair bits on a mask of independent retention probability $v$, conditional on the mask. Thus $h_N(1)=h$. Set

~~~math
                   I_i(v)=h_i(v)-h_{i-1}(v).
~~~

For fixed $v$, these increments are nonincreasing by translation and data processing. At every $0<v\le1$ and $1\le i\le N$,

~~~math
                         i I_i(v)\ll r .                               \tag{2}
~~~

In fact for $0<u\le v$ the [two-density Stam inequality (5)](a-discrete-stam-inequality-for-one-bit-prediction.md#two-retention-levels) and the binary entropy bounds there give, with $L=\ln2$,

~~~math
     I_j(u)\ge \frac u2\,
             \frac{I_j(v)}{uL+(1-u/v) I_j(v)}
                  \ge \frac14\min(u,I_j(v)).
~~~

Indeed force the last site to be present. Its mean squared prediction score at density $v$ on the other sites is at least $I_j(v)/(vL)$. Substitute this into (5) there, then multiply by $u/2$. Take $u=I_i(v)$ if positive, which is at most $v$. Summing over $j\le i$ gives $h_i(u)\ge iu/4$. The [binary Sauer bound](../2026-12-18/what-survives-independent-hints-about-every-binary-position.md#sparse-samples-and-all-signed-relations) gives $h_i(u)\le r(1+\ln(1+iu/r))$ by Jensen. This proves (2).

## Adding the larger digits

Take a fair sum $Y$ on $N$ consecutive sites immediately before the prefix carrying $V$, independently of it. The inverse automorphism allows negative indices. Put $s=q-1$ and $v=1/s$. We claim

~~~math
    \mathsf H(V)\le \mathsf H(Y+V)
              \le h+s^2(h_{N+M}(v)-h_N(v))
              \le h+C s^2 M r/N .                                    \tag{3}
~~~

The first inequality follows by conditioning on $Y$. The last one uses (2) at $N$ and decreasing increments.

Here is the [incidence argument](a-tauberian-test-after-revealing-the-low-digits-of-the-first-half.md#a-tauberian-test-after-revealing-the-low-digits-of-the-first-half) for the middle inequality. At each digit $k$, choose a uniform $k$-subset of $s$ colors, independently between sites given the digits. Its incidence row over the colors sums to $k$. For any fixed color, the incidences over the sites are independent fair bits since the mean digit is $s/2$. Independently assign each site of $Y$ a uniform color. Reveal that assignment and the sum of the outside reading and the incidence reading for each color separately. The combined readings determine $Y+V$.

Given the assignment and the incidence array, the outside readings are independent. Subadditivity thus bounds the information that the combined observations give about the array by the sum of the individual informations. For one color this last information is the entropy increase when adding a full block of $M$ fair bits after the outside mask of density $v$. Its value is at most $(h_{N+M}(v)-h_N(v))/v$. Indeed retaining those $M$ extra bits independently at density $v$ gives at least $v$ times the full increase. Expose the bits in order and use that deleting earlier bits can only increase the information about a retained bit. Sum over colors and use $\mathsf H(Y+V)-h=\mathsf I(V;Y+V)$ to obtain (3). Since $s^2\le2N/r$, this proves the upper bound in (1) for any $M\ll r$.

## A lower bound on the negative log peak

For a block of length $l$ let $\Lambda$ be its lattice of integer relations and put

~~~math
             B_t([l])=\min_{D\subseteq\Lambda}
                       ((l-\mathop{\mathrm{rank}}D)t+\ln\det D).
~~~

Use covolumes in the respective spans. We need two comparisons.

First put $a=\ln\sqrt2$ and $B=B_a([N])$. Then

~~~math
                     B\le48h,\qquad h\le B+Cr .                        \tag{4}
~~~

The first inequality is the [binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). For the second take a largest-rank minimizing lattice $D$, of codimension $k$. The [projection and Voronoi cell argument](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#upper-entropy-estimate) gives $h\le B+Ck$. Pick $k$ coordinate vectors whose projections off $D$ are independent. On this set the minimizing lattice at threshold $a$ is zero, since padding embeds it into $D$ by [inclusion of minimizers](sampling-powers-by-successive-lattice-costs.md#lattice-comparisons). Thus the binary atom comparison gives entropy at least $ka/48$ on these sites. By the binary Sauer bound this is at most $r(1+\ln(1+k/r))$, forcing $k\ll r$.

Second, for uniform independent digits in $[0,q)$ on $l$ sites, the negative log peak is at least

~~~math
                           B_{\ln q}([l])-Cl .                         \tag{5}
~~~

To see this take $D$ of largest minimizing rank $k'$ at threshold $\ln q$. Write $\Gamma$ for the orthogonal projection of $\Lambda$ off $D$ and $`D^*`$ for the dual in the span. Both $\Gamma/q$ and $`qD^*`$ have every sublattice of covolume at least one. This follows from the same minimizer comparisons, since orthogonal quotients of $D$ have determinant at most $q$ to their rank and dualizing a primitive sublattice of $`D^*`$ gives such a quotient.

Use $`\Theta_L(t)=\sum_{v\in L}\exp(-\|v\|^2/(2t^2))`$. By the [stable Gaussian bound (2) and quotient inequality (3)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) and Poisson summation,

~~~math
 \begin{aligned}
       \Theta_\Lambda(q)
          &\le\Theta_\Gamma(q)\Theta_D(q)
          \\ &=\Theta_{\Gamma/q}(1)
             \frac{(\sqrt{2\pi}q)^{k'}}{\det D}
                          \Theta_{qD^*}(1/(2\pi))
           \le e^{Cl}\frac{q^{k'}}{\det D}.
 \end{aligned}
~~~

Subtracting one word from the other words in its fiber gives distinct lattice points of norm at most $q\sqrt l$, each contributing at least $e^{-l/2}$. Divide the resulting count by $q^l$ to get (5).

Now use the [weighted sampling theorem (1)](sampling-powers-by-successive-lattice-costs.md) for a prefix $M\ll r$. It gives

~~~math
             B_{a+\frac12\ln(N/B)}([M])
                    \ge B-Cr(1+\ln(1+B/r)).
~~~

Since $r\ln2\le h\le 2B$ by independence and the binary atom comparison, the threshold on the left is at most $\ln q+O(1)$. The function $t\mapsto B_t([M])$ is increasing in the weak sense and $M$-Lipschitz as a minimum of affine functions with slopes between zero and $M$. Thus (4) and (5) prove (1).

## At an exceptional parity score

At the selected pairs in the [zero count theorem](the-next-entropy-drop-and-a-zero-count-for-the-parity-series.md#a-loss-at-a-single-index), take $N=2n$. The maximum dissociated size in the full word is at most twice the left maximum by splitting at the middle and translating. If $d_j=o(b_j)$, (1) of that theorem gives $r=o(h)$. Consequently almost the full entropy can be read using only $O(r)$ larger digits, and by (3) the information their sum gives about those digits after adding an independent preceding binary block is at most $O(r)$. The estimate does not rule out such exceptional indices.
