# Disjoint powers and a joint count at all the retained widths

Use the [finite selection and doubling rule](a-binary-count-at-the-first-doubling-of-the-relation-length.md#finite-test). Thus $n_i=2^i$, $t_i=2\ln(2n_i)$, $F_i$ is the least $\ln Y_{n_i}(x)+t_i d(x)$ and $f_i=F_i/n_i$. The set $K$ keeps the first $h$ where $d_h$ has at least doubled since the preceding kept index. In this note we assume $f_i\to0$ except where stated. We derive consequences of a failure of uniform exponential growth.

## Every power preserves degree

Let $\alpha_i$ be a minimizing lift of $x_i$ and put $H_i=\ln M(\alpha_i)$, $d_i=d(\alpha_i)$. Eventually, for every selected lift, every positive integer $q$ and every earlier sufficiently late kept $i<h$ with $h\in K$ and $i\in K$,

~~~math
 \boxed{\begin{aligned}
    d(\alpha_h^q)&=d_h,\qquad \ln M(\alpha_h^q)=qH_h,
    \\ H_i-H_h&\ge \frac{t_h d_h}{4n_h}.
 \end{aligned}}                                                      \tag{1}
~~~

The first line holds also at the unkept indices. In particular, the roots of the distinct polynomials obtained by taking **any** positive powers at the kept indices are disjoint. There is no restriction involving a two-block loss or an exponent in this assertion.

Indeed if a quotient of two distinct conjugates of $\alpha_h$ is a root of unity, group the conjugates into classes modulo roots of unity. Each class has the same size $e\ge2$ by transitivity. Multiply together the members of the class of $\alpha_h$ to obtain $\beta$. As in the [class product identity (2)](short-multiplicative-relations-and-injective-binary-readings-between-minimizers.md#orbit-counting-and-small-dimensional-subsets), the conjugates of $\beta$ are precisely the distinct class products. Thus $\beta$ has degree $d_h/e$ and log Mahler measure $H_h$, since members of each class have equal modulus. The [score bounds (1), (2), (5)](a-binary-count-at-the-first-doubling-of-the-relation-length.md#charging-all-later-visits-to-the-first-doubling) imply

~~~math
    n_h H_h+t_h d_h\le F_h
               \le n_h H_h+\tfrac32 t_h d_h/e ,
~~~

a contradiction. Thus powering is injective on the conjugates at every exponent, proving the first line of (1). For the second, use $\alpha_i$ as trial at $h$. Then $n_h H_h+t_h d_h\le n_h H_i+\tfrac32 t_h d_i$ and $d_i\le d_h/2$. At different kept indices the powered degrees differ. At the same index different exponents give different positive log measures. This proves the disjointness.

More generally, at **any** sufficiently late index $h$, every nontorsion algebraic unit $\gamma$ of degree $d'\le d_h/2$ satisfies

~~~math
                  \ln M(\gamma)\ge H_h+\frac{t_hd_h}{4n_h}.
~~~

The trial argument is identical. In particular the charged quantity $u_h=t_hd_h/F_h$ gives a lower bound $u_h f_h/4$ on the decrease past the entire degree range through $d_h/2$.

## The same bits at all the different powers

Fix $h\in K$, put $n=2^h$ and take a finite list $A$ of distinct pairs $(i,q)$ with

~~~math
    i\in K,\qquad h/2\le i\le h,\qquad q\in\mathbb Z_{\ge1}.
~~~

Write $m_i$ for the number of pairs at $i$. For any positive integer $v$ with $v\le n_i^2$ at every index used, let $J_v(A)$ be the log of the number of distinct tuples

~~~math
     \left(\sum_{a=0}^{v-1}\epsilon_a x_i^{qa}
                       \pmod{p_i}\right)_{(i,q)\in A}
         \qquad(\epsilon_a\in\{0,1\}).
~~~

All readings use the same $v$ input bits. Define

~~~math
          \sigma=\sum_{(i,q)\in A} qH_i,\qquad
          D=\sum_{i}m_i d_i .
~~~

**Theorem.** If $\sigma\le1/100$, then for all sufficiently large $h$, uniformly in the list and in $v$,

~~~math
   \boxed{\displaystyle
       v\sigma\le J_v(A)\le
         \sum_{(i,q)\in A}\ln Y_v(x_i^q)
                         \le v\sigma+D\ln(2v).}                       \tag{2}
~~~

In particular at width $n$, if the list uses at most $B$ powers per index, then

~~~math
      0\le\frac{J_n(A)}{n}-\sigma
           \le \frac1n\sum_{(i,q)\in A}\ln Y_n(x_i^q)-\sigma
           \le B u_h f_h .
~~~

Here $`\sum_{i\le h,\,i\in K}d_i<2d_h`$. Thus for one power per index the total log deficit per bit goes to zero even for growing lists. The error bound is additive and need not be small relative to $\sigma$.

### Proof

The partition at each finite coordinate agrees with that at $\alpha_i^q$. Indeed if $W$ is a difference of two binary words, and $W(\alpha_i^q)$ is nonzero, its absolute norm in the field of $\alpha_i$ is bounded by

~~~math
       v^{d_i}e^{v qH_i}
               \le\exp(2n_i\ln n_i+n_i^2/100)\lt p_i .
~~~

Vanishing modulo $p_i$ would imply divisibility of that positive integer by $p_i$. Exact vanishing always transfers by reduction. This proves the partition claim, including for the joint reading. The upper bound now follows from the [embedding estimate (2)](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact) at the powered units.

For the lower bound take all the conjugates outside the unit disk of the listed powers. By (1) these are distinct, and each minimal polynomial has at least one such conjugate. Let $T$ act by multiplication by their reciprocals, in real coordinates with one plane per complex pair. Take the vector $b$ with coordinate one in each real or complex component. Vandermonde gives cyclicity, and $|\det T|=e^{-\sigma}\ge\sqrt{48/49}$. The [binary self-affine inclusion (1)](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md) gives positive volume to the compact set

~~~math
          \mathcal A=\left\{\sum_{a\ge0}s_a T^a b:s_a\in\{-1,1\}\right\}.
~~~

The number of distinct length-$`v`$ prefixes is exactly $\exp J_v(A)$ by reversing the bits and passing to signs. Equality at an outside conjugate is equivalent to equality at the corresponding algebraic unit. These prefixes give a cover of $\mathcal A$ by translates of $T^v\mathcal A$. Comparing volumes yields (2). The empty list is immediate.

## Measuring the cost with a second ordinary count

At an individual retained index take $w_h=\lfloor n_h^{3/2}\rfloor$ and set

~~~math
        R_h=\frac{\ln Y_{w_h}(x_h)}{w_h}.
~~~

One can instead take $w_h=n_h^2$, the entire bit length at the selected prime. By (2),

~~~math
     0\le R_h-H_h\le\frac{d_h\ln(2w_h)}{w_h}
                   \ll n_h^{-1/2}u_h f_h .
~~~

Hence (5) of the selection proof gives

~~~math
        (1-O(n_h^{-1/2}))u_h
              \le 1-\frac{R_h}{f_h}\le \tfrac32 u_h .                 \tag{3}
~~~

The longer ordinary count recovers the relevant excess to within fixed factors, including when it is very small. Also (1) makes $R_h$ strictly decreasing along late retained indices.

There is a version of the joint estimate entirely in terms of these measured rates. If $\sum_{(i,q)\in A}qR_i\le1/100$, use (2). For $v$ as there,

~~~math
    -\sum_{(i,q)\in A}\frac{q d_i\ln(2w_i)}{w_i}
      \le \frac{J_v(A)}v-\sum_{(i,q)\in A}qR_i
      \le \frac{D\ln(2v)}v .                                          \tag{4}
~~~

In particular $H_i\gg(\ln i/i)^3$ by the [degree bound](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs), since $d_i\le2^i$. Thus $\sum_{(i,q)\in A} q=O(h^3)$ and the magnitude of the left endpoint is $O(h^4 2^{-h/4})$. At $v=n$ the upper endpoint is at most $B u_h f_h$ under the multiplicity bound above.

This gives several simultaneous tests on any hypothetical sequence with vanishing rate. It does not yet rule out the resulting joint counts or bound the sum of (3).
