# Decoding the first error at a fixed position

The [two-radius test](a-two-radius-test-at-an-arbitrarily-slowly-growing-position.md) uses expected matching fractions as coefficients. Here we use the **same coefficients** at one independent sampling probability and compare two translations. We prove a gap for every fixed position, uniform in the sampling probability, length, prime and multiplier.

## Two values of a polynomial

Let $x$ be nonzero in a prime field. Sample a mask $A$ on $`\{1,\ldots,n-1\}`$ with independent inclusion probability $q\in[0,1]$. For a given mask let $`\mu_A`$ be the probability law of the sum of a fair subset of the selected powers. For $0\le j\le n/2$ put

~~~math
  F_j(q)=\mathbb E_A\sum_u\min(\mu_A(u),\mu_A(u-x^j)),
    \qquad E_j(q)=q+F_0(q)+1-F_j(q).
~~~

Keep $j$ eligible for selection when $j>0$. In terms of the expected matched fractions $`a_k`$ on uniform $k$-sets,

~~~math
       F_j(q)=\sum_{k=0}^{n-1}\binom{n-1}{k}q^k(1-q)^{n-1-k}a_k(x^j).
~~~

**Theorem.** For all these inputs,

~~~math
         \boxed{\displaystyle E_j(q)\ge \frac{1}{12\sqrt{j+1}}.}      \tag{1}
~~~

The same estimate holds in a finite abelian group with $x^i$ replaced by $T^i y$ for an automorphism $T$ and a nonzero element $y$.

For $n$-bit primes and multipliers of order greater than $p^{1/3}$, **uniform exponential growth is equivalent to replacing the right side of (1) by an absolute positive constant**, for all sufficiently large inputs. The cutoff on $n$ may even depend on $j$, provided the constant does not. Alternatively test a single prescribed $j=j(n)\to\infty$ with $j\le n/2$, however slowly it grows.

## A finite comparison by decoding in order

If $q\ge1/8$ or $`F_j(q)<1/2`$, (1) follows immediately. Take $`q<1/8`$ and $`F_j(q)\ge1/2`$. An empty mask has zero overlap at a nonzero translation, so $nq\ge1/2$. Put

~~~math
           m=\min\{n-j,\lfloor 1/(4q)\rfloor\},\qquad
                         1/8\le mq\le1/4 .
~~~

Now sample **all** sites $0,\ldots,n-1$ at rate $q$. Reveal the mask and the total binary sum. Conditional on inclusion of site $i$, the least mean error probability for estimating its bit from these data alone equals half the expected overlap at $x^i$ on the other sampled sites. Indeed the two equally likely observation laws differ by exactly that translation.

For $`j\le i<j+m`$ this expected overlap is at least

~~~math
                     F_j(q)-(i-j+1)q\ge1/4.                          \tag{2}
~~~

To see this, shift every site of the experiment defining $`F_j`$ up by $i-j$. The shift is an invertible change of the sums and sends the target to $x^i$. Remove the $i-j$ sites beyond the end and remove $i$ itself if present. These deletions affect the comparison with probability at most $(i-j+1)q$. Add all missing eligible sites with independent retention. This can only increase overlap by convolution, giving (2).

Consider the following decoder of all selected bits through site $j+m-1$. Go from left to right. At a selected site subtract the previously estimated contributions and take the optimal binary decision for the remaining sum, treating the previous decisions as correct. Fix a rule to resolve ties. In a second experiment give this decoder the true previous bits at each step. At a selected site $i$ the latter error probability, averaged over the masks conditional on inclusion, is at most $`F_0(q)/2`$. Indeed after dividing out $x^i$ only the sites $1,\ldots,n-1-i$ remain as noise. Extending them to the full list can only increase the error.

The first mistake of the original decoder is also a mistake with true previous bits. Hence the event $D$ of any mistake satisfies

~~~math
                      \Pr(D)\le (j+m)q F_0(q)/2 .
~~~

Let $K$ count the retained sites in $[j,j+m)$. By (2), the original decoder makes at least $mq/8$ mistakes there in expectation, since each of its decisions is a function of the original observation alone. The number of such mistakes is at most $`K\,1_D`$. Thus

~~~math
             \Pr(D)\ge\frac{(mq)^2}{64\mathbb E K^2}
                       \ge\frac{mq}{64(1+mq)}\ge\frac1{576}.
~~~

Combining gives

~~~math
                         F_0(q)\ge\frac1{288(jq+1/4)}.               \tag{3}
~~~

If $jq\ge1/4$, then $`E_j(q)\ge q+1/(576jq)\ge1/(12\sqrt j)`$. For $`jq<1/4`$ simply remove sites $1,\ldots,j$ from the experiment defining $`F_j`$. The remaining overlap after shifting down by $j$ is at most $`F_0`$, so $`F_0\ge F_j-jq\ge1/4`$. This proves (1).

## Why the uniform version would suffice

If uniform growth holds then $r\gg n$ for the largest size $r$ of a set of sites with distinct binary sums. The [early overlap estimate (4)](../2026-12-21/when-one-power-becomes-hard-to-detect-in-random-order.md#any-nonzero-translation) gives $`F_j(q)\le (2n-1)q/r`$ uniformly. Thus either $q$ is bounded below or $`F_j(q)\le1/2`$, as needed.

In the opposite direction use the [choice of units and reducing primes](a-two-radius-test-at-an-arbitrarily-slowly-growing-position.md#moving-the-test-towards-the-start) under failure. For each fixed $v>1$ take $q=vH/\ln2$ there. The proof on the shorter interval gives $`F_j(q)\to1`$. We show

~~~math
                      \limsup F_0(q)\le 1-1/v.                       \tag{4}
~~~

On a word of length $l$, write $`G_l`$ for the mean Shannon entropy of the random sum given the sampled sites at rate $q$. The same [sharp entropy estimate (5)](a-two-radius-test-at-an-arbitrarily-slowly-growing-position.md#moving-the-test-towards-the-start) applies at $l=n,2n$ on the unit itself, since $d\ln(12n)=o(nH)$. Thus $`G_l=lH+o(nH)`$ at those two lengths. The increment $`G_l-G_{l-1}`$ equals $q$ times the information about a forced fair bit at zero given the sites and the sum. These increments decrease in $l$ by adding independent noise. At $l=n$ the increment is therefore at least $`(G_{2n}-G_n)/n=H+o(H)`$.

The information for that bit is at most $`(1-F_0(q))\ln2`$ by the chord bound for binary entropy, since $`F_0/2`$ is the least mean error probability. The equality of the labeled partitions on the first $n$ sites at the unit and in the prime field was proved in the linked argument. We used the longer word only at the unit. This proves (4).

Let $v$ decrease to one sufficiently slowly along the sequence. Then $q\to0$, $`F_0(q)\to0`$, $`F_j(q)\to1`$, contradicting any uniform positive gap. For the formulation with separate cutoffs, choose $j$ for the current unit first, then take the prime large enough for that cutoff. In particular, (3) forces $jq\to\infty$ on every sequence approaching zero error. The missing bound has to control this range.
