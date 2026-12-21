# The extra congruence in a conditional binary collision

Let $p$ be a prime of bit length $2N$ and $`\mathop{\mathrm{ord}}_p(x)>\sqrt p`$. Write $`S_v(y)`$ for the natural log of the number of binary sums on $1,y,\ldots,y^{v-1}$ in the prime field. Put $`S=S_N(x)`$, $s=S/N$, $Z=\ln(1/s)$, and use sequences with $s\to0$. For a prime $q$ and $m=\lceil N/q\rceil$, let $f,g$ be independent uniform binary polynomials of length $m$. Write

~~~math
     C_q=\Pr(f(x^q)=g(x^q)\mid f(x)=g(x)).
~~~

**Theorem.** For the single dimension $D$ in the [all-stride bound](a-lower-bound-for-the-loss-at-every-stride-in-a-prime-cycle.md#all-strides-with-one-common-dimension), uniformly when $q^3s=O(1)$,

~~~math
        \boxed{\displaystyle \ln C_q\ge -S+(2-o(1))D\ln q.}           \tag{1}
~~~

If $`S_{2N}(x)/S\to3/2`$ this gives

~~~math
         C_q\ge\exp\left(-S\left[1-(2-o(1))\frac{\ln q}{\ln N}\right]\right).
                                                                         \tag{2}
~~~

The first $D\ln q$ saving comes from counting possible outputs at stride $q$. The second uses what the ordinary reading already tells us about the output. Both estimates hold for an additional fixed finite list of simultaneous equality conditions at powers $x^j$, provided $j\le q$.

## Residues of a random word conditioned on a collision

We first give a finite entropy inequality independent of the number field. Use natural logarithms. Let $X$ be any fixed additive reading of the $m$ bits of $f$ in an abelian group, and $E$ the event that the same reading of $g$ equals $X$. Write $U=-\ln\Pr(E)$. We use $`\mathcal H_E`$ to denote Shannon entropy computed under the conditional probability law given $E$.

Let $V$ be a sum of the same bits against vectors in $(\mathbb Z/q)^b$, where $q\ge2$ is an integer. Suppose $r$ disjoint sets of positions each contain $k$ disjoint bases, each basis consisting of $b$ of these vectors. Then

~~~math
 \boxed{\displaystyle
 \mathcal H_E(V)\ge b\ln q
   -b\ln\left(\sum_{a=0}^{q-1}
                (1-\tfrac12\sin^2(\pi a/q))^k\right)-U/r.}           \tag{3}
~~~

In particular, the logarithm in parentheses is $O(\exp(-2k/q^2))$ for $k\ge q^2$. Use $\sin(\pi a/q)\ge 2\min(a,q-a)/q$ and sum the resulting Gaussian tail.

**Proof.** Put $h=f-g$ coefficientwise over the integers. The event $E$ depends only on $h$. Its conditional law has relative entropy $U$ with respect to the original product law of $h$. By the chain rule and nonnegativity of mutual information, the sum of the relative entropies on the $r$ disjoint sets is at most $U$. Fix a set $I$ on which the relative entropy is at most $U/r$.

Given $h$, every position with $`h_i=0`$ supplies an independent fair bit of $f$. All other bits are determined. Let $W$ be the sum for $V$ using just the fair positions in $I$, and $`c(h_I)`$ its collision probability for that pattern. Given $h$, the entropy of $V$ is at least that of $W$ by independence of the remaining bits. The Shannon entropy of $W$ is at least $`-\ln c(h_I)`$ by Jensen's inequality. Hence

~~~math
      \mathcal H_E(V)\ge \mathbb E_E[-\ln c(h_I)]
                  \ge -\ln\mathbb E[c(h_I)]-U/r .                    \tag{4}
~~~

The expectation on the right uses the original law. For the second inequality compare the conditional marginal of $`h_I`$ with its original law tilted by $c/\mathbb E c$, and use nonnegativity of relative entropy.

Under the original law a site is fair in the above sense independently with probability $1/2$. By finite Fourier inversion, writing $`v_i`$ for the given vectors,

~~~math
       \mathbb E[c(h_I)]
        =q^{-b}\sum_{\xi\in(\mathbb Z/q)^b}
           \prod_{i\in I}\left(1-\tfrac12
                    \sin^2(\pi\langle\xi,v_i\rangle/q)\right).
~~~

Indeed the squared modulus of the characteristic function at a fair site is $`\cos^2(\pi\langle\xi,v_i\rangle/q)`$. Retain only the $k$ bases and apply Hölder with exponent $k$ to the $k$ basis products in the sum. Each basis changes the frequency variables bijectively, so the right hand side is at most

~~~math
             q^{-b}\left(\sum_{a=0}^{q-1}
                     (1-\tfrac12\sin^2(\pi a/q))^k\right)^b.
~~~

This proves (3).

## The common residue of the two readings

Use the monic integer polynomial $G$ of degree $D$ with unit constant term constructed in [the common lift (4)–(6)](a-lower-bound-for-the-loss-at-every-stride-in-a-prime-cycle.md#a-lift-allowing-very-few-different-readings-per-residue). We have $G(x)=0$ in the prime field, $D\to\infty$ and $D\ll S/Z$. Within each modular residue of words of length $N$ there are at most $\exp(O(D/Z))$ different integral remainders modulo $G$.

Let $`G_1`$ be the monic minimal polynomial of $T^q$ in $\mathbb Q[T]/(G)$, of degree $b$. It has the powered roots of $G$, giving each the maximum of its original multiplicities among the preimages. In particular it is integral with unit constant term. Put

~~~math
       Y=f(T)\bmod G_1,\qquad V=Y\bmod q
~~~

in the power basis. The remainder of $f(T^q)$ modulo $G$ and $Y$ determine one another by the definition of $`G_1`$ and monic division. Consequently $Y$ determines $f(x^q)$ and

~~~math
             \ln|\mathop{\mathrm{supp}}Y|\le S_m(x^q)+O(D/Z).           \tag{5}
~~~

Here $`q(m-1)<N`$. On the other hand, $`G_1`$ divides the polynomial with every powered root counted with the **sum** of its preimage multiplicities. That polynomial is congruent to $G$ modulo $q$ by Frobenius on the elementary symmetric functions. Thus $`G_1\bmod q`$ divides $G\bmod q$. The ordinary remainder of $f(T)$ modulo $G$ therefore determines $V$. Taking $X=f(x)$, possibly with the additional readings in the theorem, we obtain

~~~math
                       \mathcal H_E(V\mid X)\ll D/Z.                 \tag{6}
~~~

There are at most $\exp(O(D/Z))$ possibilities even after fixing an individual value of $X$.

Every $b$ consecutive positions give a basis for $V$, since multiplication by $T$ modulo $`G_1`$ is unimodular. First suppose $q^3s\to0$. Take $k=\lceil q^2\ln(1/(q^3s))\rceil$, $r=\lfloor m/(kb)\rfloor$. We have $kb/m\ll kqs/Z=o(1)$ and $U\ll S$ by Cauchy–Schwarz and the support bound on the fixed number of readings. In particular $U/r\ll bkqs=o(b)$. Equations (3) and (6) now show that the conditional mutual information satisfies

~~~math
              \mathcal I_E(X;Y)\ge\mathcal I_E(X;V)
                               \ge b\ln q-o(D).                      \tag{7}
~~~

## Converting the information to a probability

Given $E$ and $X$, the two words are independent draws from the same fiber. Their probability of equal outputs at $x^q$ is at least the exponential of minus the Shannon entropy of the output within that fiber. Average and apply Jensen, (5) and (7) to get

~~~math
       -\ln C_q\le\mathcal H_E(f(x^q)\mid X)
            \le \mathcal H_E(Y\mid X)
            \le S_m(x^q)-b\ln q+o(D).                                \tag{8}
~~~

Finally the [merger estimate (10)](a-lower-bound-for-the-loss-at-every-stride-in-a-prime-cycle.md#an-additional-loss-from-mergers-of-roots) gives

~~~math
         S-S_m(x^q)\ge D\ln q
              +(1-o(1))(D-b)\ln(1/(qs))-o(D).
~~~

Here $qs\to0$, $q\le N/D$ eventually and $\ln(1/(qs))\ge 2\ln q$. Thus even the multiplicities lost from $b$ are covered, proving (1). For (2) use $D\ln N\ge(1-o(1))S$ from the same all-stride theorem.

For the rest of the stated range it suffices to consider $q\to\infty$ with $q^3s=O(1)$. More generally, whenever $qs\le1$, put $k=\min(q^2,\lfloor1/(qs)\rfloor)$. Then $kb/m\ll1/Z$ and $U/r\ll b$. The sum in (3) is $O(1+q/\sqrt k)$ by the same Gaussian comparison. Thus in (8) the information gain is at least $b\ln k/2-O(D)$. Apply [the finite merger estimate (9)](a-lower-bound-for-the-loss-at-every-stride-in-a-prime-cycle.md#an-additional-loss-from-mergers-of-roots) with this $k$. Its width condition holds since $(k+1)Dq/N\ll1/Z$, and its error is $O(D)$. Combining gives

~~~math
       \ln C_q\ge -S+D\ln q+
              D\min\{\ln q,\tfrac12\ln(1/(qs))\}-O(D)
                      \qquad(qs\le1).                                \tag{9}
~~~

For $q^3s=O(1)$ the minimum is $\ln q-O(1)$, so (1) and (2) follow for unbounded primes tending to infinity as well. Bounded prime subsequences fall under the first proof.

At a fixed prime $q$, (2) still gives a saving tending to zero as a fraction of $S$. The [conditional probability criterion (2)](what-an-ordinary-collision-implies-at-a-prime-power-reading.md#a-question-about-one-conditional-probability) needs a positive fraction along arbitrarily large fixed primes. The entropy inequality isolates one possible improvement. It would suffice to exhibit a common observation of the two readings with entropy proportional to $S$ under the collision law, allowing $o(S)$ uncertainty given each reading.
