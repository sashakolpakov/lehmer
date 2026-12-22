# Entropy and support on longer words from one endpoint

Let $p$ be prime, $`x\in\mathbb F_p^\times`$, $n\ge2$ and $`0\le k<n`$.
For a set $A$ of sites let $`X_A`$ be the sum of the $x^i$ for $i\in A$
with independent fair binary coefficients. Take $A$ uniform of size
$k$ in $`\{1,\ldots,n-1\}`$. Use natural logarithms and put

~~~math
  h=\mathbb E_A\mathsf H(X_A),\qquad
  J=\mathbb E_A\big(\mathsf H(X_A+B)-\mathsf H(X_A)\big),
~~~

with $B$ a fresh fair bit. Thus $`J=j_k\ln 2\le d_k\ln 2`$ in the
[fixed-size endpoint notation](one-endpoint-on-a-uniform-set-of-fixed-size.md).
For an integer $m\ge1$ write $`Y_m`$ for the full binary support on
$[0,m)$, $`S_m=\ln|Y_m|`$ and $`H_m=\mathsf H(X_{[0,m)})`$.
Write $`K Y_m`$ for the $K$-fold sumset, allowing repetitions, so the
coefficients independently range through $0,\ldots,K$.

## Simultaneous bounds

If $J=0$, every sampled sum is uniform on the prime cycle by invariance under translation by one. Thus $`h=H_m=\ln|K Y_m|=\ln p`$ for $m\ge n$ and $K\ge1$. Assume $`0<J\le J_0`$ for a sufficiently small absolute $`J_0`$. Put

~~~math
   L_m=\ln\left(2+\frac h{mJ}\right),\qquad R=nJ L_n .
~~~

For all integers $m\ge n$ and $K\ge1$,

~~~math
 \begin{aligned}
  0\le H_m-h&\le mJ,
  \\ 0\le\ln|K Y_m|-h
     &\ll mJ L_m+
               R\ln\left(2+\frac{m(K+1)}R\right).
 \end{aligned}                                                        \tag{1}
~~~

The constants are absolute. There is no relation between the size of
the prime and the word length, and no order hypothesis. In particular

~~~math
       S_n-h\ll nJ\ln^2(2/J),\qquad
       S_n\le k\ln 2+O(nJ\ln^2(2/J)).                                \tag{2}
~~~

If $J\to0$, simultaneously along all choices with $m\ge n$,

~~~math
        mJ=o(n),\qquad \ln K=o\big(1/(J\ln(2/J))\big),
~~~

we have $`\ln|K Y_m|=h+o(n)=S_n+o(n)`$. Indeed $h\le n\ln2$,
$t\ln(2+1/t)\to0$ as $t\downarrow0$ and eventually $m/n\le1/J$.
This includes every fixed power of $1/J$ as a digit bound.
All lists of integer coefficient sets with diameter at most $K$
on these $m$ sites have the same upper bound by translation.

For example, if $k/n\to1/2$ and $`d_k\to0`$, a positive limiting full
rate requires the same log size up to $o(n)$ at all these lengths
with the full alphabets $0,\ldots,K$. A typical mask already accounts for it in entropy.
In fact $`S_n-\mathsf H(X_A)`$ is nonnegative, with mean bounded by (2),
so the assertion follows by Markov's inequality. This does not
exclude a positive rate on the original word.

## Prepending noise

Start with the sampled mask, and prepend fair bits at $0,-1,-2,\ldots$
in that order. At each step the expected entropy increase is at most
$J$. To see this, inspect the next $n-1$ sites after the new bit,
scaling the new power to one. The first $l$ are full, the others
are the restriction of the original sample to a fixed set of
$n-1-l$ positions, where $l$ is the number of previously prepended
bits capped at $n-1$. This mask contains a coupled uniform $k$-set
on the $n-1$ sites. Indeed put the unused original positions in
bijection with the full sites. Extra independent bits can only
decrease the information about the fresh bit by data processing.
After $m$ steps the prepended sites give a full block,
so $`H_m\le h+mJ`$. Also $`H_m\ge h`$ by adding independent noise
to each original mask.

For $a\ge1$ integral let $`Z_{a,m}`$ be the sum of $a$ independent
copies of $`X_{[0,m)}`$. Then

~~~math
                    \mathsf H(Z_{a,m})\le h+(m+n+a m)J .              \tag{3}
~~~

Start with a full block $[0,m+n)$ and add the $a m$ bits one at a
time. Every such bit has $n-1$ following sites already present,
so again each costs at most $J$. The entropy of the final sum is
at least the entropy of $`Z_{a,m}`$ by independence.

## Repetition and the dimension of the projection

Let $`\Lambda_m\subseteq\mathbb Z^m`$ be the relation lattice of the
first $m$ powers. At a fixed large absolute $v$ let $`M_m`$ be a
greatest-rank minimizer of

~~~math
 C_v(m)=\min_{M\subseteq\Lambda_m}
        \big\{\ln\det M+v(m-\mathop{\rm rank} M)\big\},
 \quad b_m=m-\mathop{\rm rank} M_m ,
~~~

with covolumes taken in the spans. We claim

~~~math
           C_v(m)\le h+O(mJ L_m),\qquad
                           b_m\ll R\quad(m\ge n).                     \tag{4}
~~~

We give details of the dependence on the number of copies. For every
fixed $v>0$, some $`c_v,C_v'>0`$ give, for large $a$,

~~~math
  \mathsf H(Z_{a,m})\ge
   (1-C_v'e^{-c_v a})\ln\det M_m+(v-C_*)b_m                         \tag{5}
~~~

with $`C_*`$ absolute. Indeed the collision probability is the average
over $u\bmod p$ of

~~~math
     \prod_{i\lt m}\cos^{2a}(\pi u x^i/p)
       \le \exp\left(-\frac a2\sum_{i\lt m}
                           (1-\cos(2\pi u x^i/p))\right).
~~~

Apply the [large-parameter Gaussian argument](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#large-parameters)
with its parameter $a/2$ and minimizing threshold $v$. Explicitly
at $\sigma=2\sqrt{a/2}/\pi$ the average is at most

~~~math
 \frac{\Theta_{M_m}(\sigma)}
      {\Theta_{\mathbb Z}(\sigma)^{m-b_m}}
       \frac{\Theta_\Gamma(\sigma)}
      {\Theta_{\mathbb Z}(\sigma)^{b_m}}
 \le (\det M_m)^{-1+C_v'e^{-c_v a}}
                             (C_0e^{-v})^{b_m}.
~~~

Here $`\Theta_D(\sigma)=\sum_{u\in D}\exp(-\|u\|^2/(2\sigma^2))`$,
$\Gamma$ is the orthogonal projection of $`\Lambda_m`$ off $`M_m`$,
and $\sigma\ge e^v$. The first factor uses the
[relative Gaussian estimate (4)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice)
on the dual as in the cited argument. The second uses weak stability of
$e^{-v}\Gamma$, with absolute $`C_0`$. Taking negative logs proves (5)
since Shannon entropy dominates collision entropy.

On the other hand

~~~math
                 h\le H_m\le\ln\det M_m+C_1 b_m                      \tag{6}
~~~

with $`C_1`$ absolute. This is the
[projected covariance bound](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-deterministic-side)
applied on all $m$ coordinates. In detail, project the word off
the span of $`M_m`$ and let $`M_0`$ be the saturation of $`M_m`$ in
$\mathbb Z^m$. The projected integer lattice has covolume
$`1/\det M_0`$ and each projection permits at most $`[M_0:M_m]`$
readings. The projection has covariance trace $`b_m/4`$.
Adding independent uniform noise on a centered Voronoi cell adds
at most $`b_m/12`$ to the trace, by projecting the centered unit cube
and taking a nearest representative modulo the lattice. The
representative is uniform on that cell by the induced surjection
of tori. The differential entropy after adding the noise is the
projected discrete entropy minus $`\ln\det M_0`$. Gaussian maximality
bounds this differential entropy by $`O(b_m)`$, proving (6).
When $`b_m=0`$ only the index is needed.

Fix $`v>C_*+C_1+2`$. Choose $`a=\lceil C L_m\rceil`$ with $C$
sufficiently large in terms of this fixed $v$. Then
$`\epsilon=C_v'e^{-c_v a}\le1/2`$ and $\epsilon h\ll mJ$.
From (3) and (5),

~~~math
  \ln\det M_m+(v-C_*)b_m\le h+O(mJ L_m).
~~~

Combining with (6) gives $`b_m\ll mJ L_m`$ and the first bound in
(4). In particular $`b_n\ll R<n`$ for sufficiently small $`J_0`$,
where the strict inequality holds also after multiplying $R$ by
the implied constant.

For completeness $`b_m`$ is nonincreasing from this point on.
By [nesting of minimizers](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#one-deletion-and-its-cost),
the zero-padded and the once-shifted $`M_m`$ lie in $`M_{m+1}`$.
They span at least one dimension more than $`M_m`$ whenever its
rank is positive, by considering the last nonzero coordinate.
Thus $`b_m\le b_n`$, completing (4).

## Counting the longer words

Use the projection in (6), now on $`\{0,\ldots,K\}^m`$. For $`b=b_m>0`$
the projected unit segments generate a zonotope of volume at most
$\sqrt{\binom mb}$, by the absolute-minors formula, Cauchy–Schwarz
and Cauchy–Binet. Following the
[projected cube count](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube),
pack the fundamental parallelepiped of any independent $b$ of these
segments separately on each coset of their span over the integers.
It lies inside the zonotope, so the packed region is contained in
the $(K+1)$-fold dilation of the zonotope. After allowing the index
$`[M_0:M_m]`$ this yields

~~~math
        |K Y_m|\le (\det M_m)(K+1)^b\sqrt{\binom mb},
~~~

also valid for $b=0$. Now use (4), $\binom mb\le(em/b)^b$ for $b>0$
and the monotonicity of $t\ln(2+m(K+1)/t)$ for $t>0$ to get (1).
