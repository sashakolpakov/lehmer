# Aligning two copies of an arbitrary signed matching

## A power gain without a hypothesis on the distances

Let $\alpha$ be a nontorsion algebraic unit with $H=\ln M(\alpha)\to0$. On $[0,n)$ take $m$ disjoint pairs of positions $`a_i,a_i+g_i`$ with $`g_i>0`$, and signs $`\sigma_i=\pm1`$. Choose bits $`b_i`$ uniformly subject to $h$ independent affine binary equations. Set

~~~math
  Y=\sum_i b_i\alpha^{a_i}(1+\sigma_i\alpha^{g_i}),\qquad
  R=-\ln\max_y\Pr(Y=y),\qquad N=(m-4h)_+,\qquad L=\ln(1/H).
~~~

Then, with an absolute implied constant,

~~~math
      \boxed{\displaystyle
          R\gg NH\left(\frac{H^2 N}{nL}\right)^{4/17}.}             \tag{1}
~~~

For $N\asymp n$ this improves the [general bound](the-exceptional-distances-of-a-signed-matching.md#a-lower-bound-uniform-over-disjoint-pairs) of order $NH^{3/2}$ by a factor of order $H^{-1/34}L^{-4/17}$. No multiplicity or progression assumption on the pair distances is needed.

At [retained near-minimizers of vanishing rate](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-cost-of-the-powered-factors), all binary words through length $n$ have the same equality partition at $\alpha$ and at the original prime. Complementary bits change the signed experiment only by a translation. With $S$ the ordinary log count and $s=S/n\sim H$, (1) therefore gives $\gg S s^{8/17}/\ln(1/s)^{4/17}$ nats for any perfect matching, even with $o(n)$ checks. This still allows a vanishing fraction of $S$.

## The cost and the metric on distances

Suppose $N>0$. Write $\rho=R/(NH)$ and $A=nL/N$. The general bound gives $\rho\gg\sqrt H$. Thus if $A\ge H^{-1/8}$ we already have (1), since $H^{8/17} A^{-4/17}\le\sqrt H$. Assume $`A<H^{-1/8}`$. We show it is impossible that

~~~math
              \rho\le c H^{8/17} A^{-4/17}                           \tag{2}
~~~

for an absolute sufficiently small $c>0$.

For a list $\mathcal B$ of elements of $\mathbb Z[\alpha]$ write $`F_t(\mathcal B)`$ for the negative log integral of the [common projection test (3)](signed-pairs-with-distances-in-a-progression.md#a-common-projection-test), with cosine potential and fixed $t>0$. For a character $\chi$ that potential on $b$ is $1-\Re\chi(b)$. At $t=1/16$ there is a sublist $J$ of exactly $N$ pairs for which

~~~math
       F_t\big((\alpha^{a_i}(1+\sigma_i\alpha^{g_i}))_{i\in J}\big)
                         \le R .
~~~

This is the [Fourier bound before Gaussian comparison](../2026-12-22/the-cost-of-a-full-signing-after-arbitrary-parity-tests.md#fourier-inversion-on-the-affine-space), dropping excess columns if necessary.

Use the probability measure $\mu$ in the [projection identity (4)](signed-pairs-with-distances-in-a-progression.md#a-test-for-all-multiples-at-once). For integers $g$ and $\eta=\pm1$ put

~~~math
       d(g,\eta)=\|z^g-\eta\|_{L^2(\mu)},\qquad
       d(g,\eta)^2=2(1-\eta v_{|g|}).
~~~

We have $d(-g,\eta)=d(g,\eta)$ and
$d(g+g',\eta\eta')\le d(g,\eta)+d(g',\eta')$ by multiplication by unit phases. By the [exceptional distance count (2)](the-exceptional-distances-of-a-signed-matching.md#counting-and-using-the-exceptional-distances),

~~~math
      \#\{g\in\mathbb Z:d(g,\eta)\le u\}\ll 1+u^2/H
                            \qquad (0\le u\le1/2).                  \tag{3}
~~~

The [two bounds (5)](the-exceptional-distances-of-a-signed-matching.md#from-the-projection-to-the-largest-atom) apply on $J$. Indeed their proof uses just the common integral bound, which persists upon dropping entries. Thus $`\sum_{i\in J}d(g_i,-\sigma_i)^2\ll N\rho`$ and each signed distance occurs $O(N\rho)$ times. Keep one sign $\sigma$ and a sublist of $\gg N$ pairs with
$`d(g_i,-\sigma)\ll\sqrt\rho`$, by Markov's inequality and pigeonholing. Write $D$ for the distinct distances kept and $`w_g`$ for their multiplicities. In particular

~~~math
         \sum_g w_g\gg N,\qquad \max_g w_g\ll N\rho,\qquad
                              |D|\gg 1/\rho .                       \tag{4}
~~~

## A collision with five coordinates

Choose the integer

~~~math
      K=\left\lfloor H^{-1/34} A^{9/34}\right\rfloor,\qquad M=K^4 .
~~~

Then $K\to\infty$ and $K^2\rho\ll H^{7/17} A^{5/17}=o(1)$ by (2). We use $KD$ here for the dilate $`\{Kg:g\in D\}`$. The triangle inequality and (3) give

~~~math
                |D-KD|\ll K^2\rho/H .
~~~

Indeed all the integers on the left have distance $O(K\sqrt\rho)$ for the same sign $(-\sigma)^{K+1}$. The additive one in (3) is absorbed by $\rho\gg\sqrt H$.

Map $D^5$ to $(D-KD)^4$ by

~~~math
               (g_0,\ldots,g_4)\longmapsto
                           (g_i-Kg_{i-1})_{1\le i\le4}.
~~~

There must be a collision. Otherwise (4) implies $H^4\ll K^8\rho^9$, whereas (2) gives $K^8\rho^9\le c^9 H^4$. Subtract the two inputs and choose their order so the first difference $q$ is positive. It cannot be zero since each next difference equals $K$ times the preceding one. We obtain

~~~math
                    q,Kq,K^2q,K^3q,K^4q\in D-D .
~~~

Each has $d(\cdot,1)\ll\sqrt\rho$. Expanding integers below $M$ in base $K$, and using the last difference at $M$, now gives

~~~math
   \max_{0\le l\le M} d(lq,1)\ll K\sqrt\rho=o(1),\qquad
   \left|D+\{0,q,\ldots,(M-1)q\}\right|\ll K^2\rho/H .              \tag{5}
~~~

The cardinality bound follows from (3) with sign $-\sigma$. The progression in (5) need not lie in $D-D$.

## Counting pairs of pairs

Sum the weights $`w_g`$ on each fiber of $(g,l)\mapsto g+lq$ for $g\in D$, $`0\le l<M`$. By Cauchy–Schwarz and (5), the sum of squared fiber weights satisfies

~~~math
     M\sum_g w_g^2+
           2\sum_{j=1}^{M-1}(M-j)\sum_g w_g w_{g+jq}
                         \gg N^2 M^2 H/(K^2\rho),
~~~

extending weights by zero. The diagonal is $O(MN^2\rho)$. Its ratio to the lower bound is $O(\rho^2/(K^2H))=O(c^2/A)$ by (2) and the choice of $K$. Hence

~~~math
                  \sum_{j=1}^{M-1}\sum_g w_g w_{g+jq}
                         \gg N^2 K^2 H/\rho .
~~~

There are $O(L)$ dyadic ranges of $j$ since $`A<H^{-1/8}`$. Each ordered pair of pairs counted has a shift $`a_i-a_{i'}`$ between its initial sites, with fewer than $2n$ possibilities. Thus for one shift and one range $`J_0/2\le j\le J_0`$ with $`J_0\le M`$ we obtain

~~~math
                         m'\gg \frac{N^2 K^2 H}{nL\rho}             \tag{6}
~~~

aligned pairs of pairs. We can use ranges starting at the top and halving, with integer upper endpoints.

## Subtracting the aligned columns

Translate two copies by nonnegative offsets whose difference realizes that shift, so the two initial sites of every counted pair of pairs agree. Within each copy each initial site occurs at most once, so there is no reuse. Subtract the two columns. The initial powers cancel and the remaining endpoints have distance $jq$. These new edges have maximum degree at most two since each copy had disjoint endpoints. Greedily keep at least $m'/3$ disjoint edges, and choose their overall signs to obtain columns $\alpha^a(1-\alpha^{jq})$. Call this list $\mathcal C$.

We have $`F_{t/2}(\mathcal C)\le2R`$. Indeed the potential on a difference is at most twice the sum of the two potentials, by $`1-\Re z=|1-z|^2/2`$ on the circle. The cost of the union of the two original lists, counting multiplicities, is at most the sum of their costs. To see this, each exponential of a negative potential has a Fourier expansion with nonnegative coefficients by expanding $\exp(t(z+\bar z)/2)$. The integral of a product is at least the product of the two integrals by keeping their constant terms. Translating a list preserves its cost since $\alpha$ is a unit.

On the other hand $`F_{t/2}(\mathcal C)\gg Hm'`$ by the [common projection test (3)](signed-pairs-with-distances-in-a-progression.md#a-common-projection-test). In its notation take

~~~math
        w=J_0^{-1}(I-T^q)^{-1}u,\qquad
        (I-T^{jq})w=J_0^{-1}\sum_{l=0}^{j-1}T^{lq}u .
~~~

The inverse exists by the spectral condition. The vector on the right has norm at most one, and its inner product with $u$ is at least $(1-o(1))/2$ by (5) and $`j\ge J_0/2`$. This lower bound is independent of the dyadic range.

Combining this with (6) gives

~~~math
      \rho^2\gg K^2 H/A\asymp H^{16/17}A^{-8/17},
~~~

contrary to (2) for small enough $c$. This proves (1).
