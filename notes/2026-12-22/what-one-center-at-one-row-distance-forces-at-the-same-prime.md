# What one center at one row distance forces at the same prime

## An unconditional range of the one-distance test

Let $`n=\lceil\log_2 p\rceil`$ and let $x$ have order at least $n$ modulo the prime $p$. Take $N=qL$ with $n/2\le N\le n$ and $q\ge16$. Use the [row distance of binary words](exact-distances-in-rows-of-an-individual-binary-word.md#a-test-without-a-random-mask), $j=\lfloor q/8\rfloor$ and $r=j/q$. For any center $`X\in\{0,1\}^N`$ and any target $y$ set

~~~math
        D_y(X)=\#\{Y:[Y]=y,\ d_R(X,Y)=j\}.
~~~

Write $\mathcal H(t)=-t\ln t-(1-t)\ln(1-t)$ and define

~~~math
            c_*=\frac{4}{9}\frac{\mathcal H(1/8)}{1/8}.
~~~

**Theorem.** For each fixed $\epsilon>0$, at every sufficiently large prime,

~~~math
         L\ge (c_*+\epsilon)
                    \left(\frac{\ln n}{\ln\ln n}\right)^3
          \quad\Longrightarrow\quad
                   \boxed{D_y(X)\le 2^{Lj}\quad\text{for all }X,y.}   \tag{1}
~~~

Here $`c_*\simeq1.340`$. The desired result would allow an absolute lower threshold on $L$ for the original target $[X]$ and at least half the centers. The range below (1) remains open in general.

More precisely let $`S_n`$ be the log number of binary sums on **all $n$ sites**, $`u_n`$ the negative log collision probability there for two independent fair words, and $`g=u_n/n`$. If a single center and target violate the bound as $L\to\infty$, there is a nontorsion unit $\alpha$ whose minimal polynomial vanishes at $x$ modulo $p$, with degree $d$ and log measure $H$ satisfying

~~~math
 \boxed{\begin{aligned}
       \max(H,g,S_n/(2n))&\le(1+o(1))\frac{\mathcal H(r)}{r L},
                        \\ d&\ll q/\ln L .
 \end{aligned}}                                                      \tag{2}
~~~

This does not assume the availability of a lift preserving all binary equalities. Every quantity in (2) refers to the given prime and multiplier or the unit supplied there.

## Shifts through one period

Take any nonempty set $I$ of $j'$ whole rows, of any cardinality $m=j'L$. Write $`A_I`$ for the negative log largest atom of a fair word on $I$. Use the cost

~~~math
      C_v(J)=\min_{M\subseteq\Lambda_J}
        \{\ln\det M+v(|J|-\mathop{\mathrm{rank}}M)\},\qquad
      \Lambda_J=\{z\in\mathbb Z^J:\sum_{i\in J}z_i x^i=0\bmod p\}.
~~~

The determinant is the covolume in the span and the zero lattice has determinant one. An integer argument denotes the initial interval of that size. We claim

~~~math
                \frac{C_v(n)}n\le
               \frac{1}{1-1/L}\frac{C_v(I)}{m}
                       \qquad(v>0,\ L>1).                             \tag{3}
~~~

The cost is [monotone, submodular and translation invariant](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#translating-the-mask-before-lifting). In particular $`C_v(k)/k`$ decreases weakly by concavity, using consecutive intervals differing by a shift of one. Clip each of $I,I+1,\ldots,I+q-1$ to $[q,N)$. Each position in this interval occurs exactly $j'$ times, since its $q$ possible preimages run once through the residues modulo $q$ inside $[0,N)$. By diminishing increments, the cost of a subset is at least the sum on its positions of the successive cost increments for the full interval, in the same order. Summing gives

~~~math
                q C_v(I)\ge j' C_v(N-q)
                           \ge j'(N-q) C_v(n)/n ,
~~~

as claimed. The loss tends to zero even for a single row.

For example the [binary lattice comparison (1)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) gives $`S_n\le 2C_v(n)`$ and $`C_v(I)\le48A_I`$ for $v=\ln\sqrt2$. Thus for every $L>1$,

~~~math
         D_y(X)\le 2^{Lj}\binom qj
                        \exp\left(-\frac{(L-1)j S_n}{96n}\right).
~~~

Indeed with any given $j$ changed rows, fixing the outside bits leaves at most $`2^{Lj}e^{-A_I}`$ assignments.

## Recovering the leading constant

Suppose $`D_y(X)>2^{Lj}`$. Some mask $I$ of $j$ rows must satisfy

~~~math
                  A_I\lt\ln\binom qj\le q\mathcal H(r).
~~~

Set $v=L^{-1/2}$. The [absolute Fourier average estimate (4)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#a-low-threshold-for-arbitrary-lists) and Fourier inversion give $`C_v(I)\le(1+o(1))A_I`$. By (3), putting $`b=C_v(n)/n`$,

~~~math
                 b\le (1+o(1))\frac{\mathcal H(r)}{r L}
                          \ll 1/L .
~~~

In particular $b\lt v/4$ for large $L$. By [the interval estimate (11) and lifting lemma (12)–(13)](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#before-saturation-in-the-prime-field), the largest-rank minimizer $M$ for $`C_v(n)`$ has codimension

~~~math
      k\le\frac{2nb}{\ln(1/(1-e^{-2v}))}\ll nb/\ln L .
~~~

The lemma applies with upper threshold $U=v$ since $nb+2kv=o(n)\lt\ln p$. This gives the asserted unit with $H\le b$ and $d\le k\ll q/\ln L$.

Apply the [collision upper bound (1)](../2026-12-20/a-sharp-lattice-upper-bound-for-ordinary-binary-collision-entropy.md#any-list-in-an-abelian-group) and the [support bound by projection](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) to this same $M$. We get

~~~math
      u_n\le \ln\det M+k\ln 2,\qquad
      S_n\le 2\ln\det M+k\ln 2 .
~~~

Using $\ln\det M\le nb$ proves (2).

Finally along violations with $L\to\infty$ one has $H\to0$, hence $d\to\infty$ by the integer coefficient bounds at fixed degree. In particular $q\to\infty$ and $r\to1/8$. The [degree estimate following (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) gives

~~~math
           H\ge(9/4-o(1))(\ln\ln d/\ln d)^3
             \ge(9/4-o(1))(\ln\ln n/\ln n)^3
~~~

since $d\le n$ and the function is eventually decreasing. Comparison with (2) proves (1).
