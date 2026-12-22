# All the short progressions at a change of word length

## A restriction on the original minimizing multipliers

Use the [ordinary counts and the changes of length](a-tauberian-test-from-changes-of-the-winning-word-length.md#the-finite-counts) at $`n_j=2^{j^2}`$. Let $`W_j`$ be the minimum count at that bit length. Suppose the winning length changes to $`n=n_j`$ between $m$ and $m+1$, with $m\le j^2 n$. These are the [retained changes](a-tauberian-test-from-changes-of-the-winning-word-length.md#which-changes-matter). Write

~~~math
       a=\frac{n-d_m}{m},\qquad
       g=\frac{\ln W_j}{n},\qquad
       T=10^{-6}\frac{\ln(1/g)}g,\qquad
       l=\left\lfloor\frac{n_{j-1}}{j^{10}}\right\rfloor .
~~~

Assume $j$ sufficiently large and $g$ sufficiently small, with absolute cutoffs. Take **any** minimizing prime and multiplier $(p,x)$ for $`W_j`$. Use any progression of at most $l$ positions of positive integral step in $[0,n)$ and any nonempty subset $I$ of that progression, of size $k$. Let $2\le B\le e^{T/2}$ be an integer. The largest number $F$ of digit assignments $`0\le b_i<B`$ with the same value of $`\sum_{i\in I}b_i x^i\bmod p`$ satisfies

~~~math
    \boxed{\displaystyle
          \ln F\le 200 k B^2 T e^{-2T}\le200 k T e^{-T}.}            \tag{1}
~~~

In particular, all these masks give at least $B^k\exp(-200 k T e^{-T})$ different sums. The estimate includes the ordinary binary count. There is no coprimality restriction on the step. For $B\sqrt{k}\le e^T$ all the sums are distinct.

In particular, if uniform growth fails, the entire divergent part of the switch sum survives on minimizing pairs satisfying (1) simultaneously for every progression and mask above. Indeed then $g\to0$, and the discarded changes already have finite total weight. The remaining problem is to bound the sum under this restriction.

## The degree that must enter

We first record an arithmetic consequence of a change. Let $`H_b`$ be the least positive log Mahler measure through degree $\lfloor b\rfloor$ among units. Then

~~~math
       H_l\ \ge\ g+c a g,\qquad
       H_{n/40}\ \le\ g                                           \tag{2}
~~~

for some absolute $c>0$. The second inequality follows from the [original binary inverse estimate (1)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime).

For the first, the winner at $m+1$ beats the specific trial $`n_{j-1}`$. Hence

~~~math
 \log_2(t_{j-1}/t_j)
     \ge\frac{n-n_{j-1}}{m+1}\ge a/4,\qquad
         a\ge 1/(2j^2),\qquad (\ln 2)t_j\ge g .
~~~

At the preceding bit length, the [degree comparison (4)](../2026-12-21/a-tauberian-test-at-one-odd-frequency-for-the-original-binary-counts.md#comparison-with-a-monotone-sequence) with the trial degree cutoff $l$ gives $`(\ln2)t_{j-1}\le H_l+O(j^{-8})`$ when $`H_l<(\ln2)/300`$. A minimizing unit has log discriminant plus its degree times the log degree at most $`O(l\ln(2l))=O(n_{j-1}j^{-8})`$. The degree-one prime estimate there gives a reduction of sufficiently large order, and the packing and rounding errors are $O(j^{-8})$. The [prime bound (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) gives $g\gg j^{-6}(\ln j)^3$. The error is $o(ag)$ and $2^{a/4}\ge 1+a(\ln2)/4$, proving the first inequality. When $`H_l\ge(\ln2)/300`$, take the cutoff on $g$ sufficiently small and use $`a\le 4\log_2((\ln2)/g)`$, so $ag\to0$.

## Raising the projection threshold while keeping the sharp measure bound

Here we need both the measure bound $h\le g$ and control of short relations at a growing threshold in the **same** lift. For the modular kernel of the first $w$ powers use

~~~math
         C_s(w)=\min_M\{\ln\det M+s(w-\mathrm{rank}\,M)\},
~~~

where $\det$ denotes covolume and $M$ ranges over integer sublattices of that kernel. Take a greatest-rank minimizer. Put $u=\ln\sqrt2$, $`b=C_u(n)/n`$. The [binary and codimension estimates (1), (7)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) give $`0<b\le48g`$ and codimension at most $4nb/\ln(1/b)$ at width $n$ and threshold $u$. Test this same lattice at $T$. For sufficiently small $g$,

~~~math
        C_T(n)\le nb+\frac{4nbT}{\ln(1/b)}<0.001n .
~~~

The [projection adjustment](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#adjusting-the-projection) can therefore start at $T$ itself. For precision, advance in width until consecutive codimensions agree. The codimension decreases by at least one per preceding step and each step costs at most $T$, so the first equality costs at most $0.002n$. At any equality at threshold $s$ and codimension $f$, if $200ns e^{-2s}>f/100$, double $s$ and advance to the next equality. The extra cost is at most $3sf$, bounded by $60000ns^2 e^{-2s}$. The sum over $s=T,2T,\ldots$ is $o(n)$ as $g\to0$. All costs are below $\ln p$, so $f\ge1$ and the procedure terminates.

The final lattice at some $w\ge n$ is the lattice of all fitting multiples of a monic polynomial $Q$ of degree $f$ vanishing at $x$, with unit constant term. Indeed the [consecutive-width and saturation argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives a primitive polynomial, and the cost below $0.003n$ gives $`(w-f)\ln M(Q)<0.003n`$ by Jensen, with $f\le0.003n/s$. Choose any irreducible factor vanishing at $x$ and any root $\alpha$ of it. The argument [excluding cyclotomic factors and recovering the overlap](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#keeping-the-gain-from-overlapping-windows) applies unchanged. In detail the initial lattice at $n,T$ is contained in the final span by nesting. A cyclotomic factor vanishing at $x$ would have order at least $n$, forcing log determinant per rank at least $(\ln2)/3$ on this initial lattice, impossible by its cost and rank. The final projection loses at most $200ns e^{-2s}\le f/100$ in the log count in the remainder ring. The binary volume and overlap argument gives

~~~math
                     ng\ge n\ln M(\alpha)+0.38 f.
~~~

We use it at $`g<(\ln2)/68`$. This proves $h=\ln M(\alpha)\le g$.

## Why all steps work

Group the conjugates of $\alpha$ according to equality modulo roots of unity. Their products within each class are the conjugates of a reduced unit $\beta$, with $\ln M(\beta)=h$, by the [class product identity (2)](../2026-12-19/short-multiplicative-relations-and-injective-binary-readings-between-minimizers.md#orbit-counting-and-small-dimensional-subsets). Here reduced means that no quotient of distinct conjugates is torsion. Write $r=\deg\beta$ for the number of classes. By (2), $r>l$. For **every** integer $q\ge1$,

~~~math
                   [\mathbb Q(\alpha^q):\mathbb Q]\ge r>l,            \tag{3}
~~~

since conjugates from different classes stay different under powering.

Pad differences of assignments on $I$ to the final width $w$ and project off the final minimizing span. Two different assignments in the same fiber have different projections. Otherwise their difference vanishes at $\alpha$, contradicting (3) after removing the common initial power and viewing it as a nonzero polynomial of degree less than $l$ in $\alpha^q$, where $q$ is the step.

Subtract one assignment in the fiber from each of the others and include zero. These projected points have norms at most $B\sqrt k$. In their span they lie in a lattice of rank at most $k$ with every rank-$`v`$ subdeterminant at least $e^{sv}$. Indeed this holds throughout the projected kernel by the greatest-rank choice, and one may take the subgroup generated by the projected differences. This proves the exact assertion since nonzero lengths are strictly larger than $e^s$. The [Gaussian projection count (4)](../2026-12-19/bounded-expansion-or-exponential-growth-at-the-original-bit-length.md#how-many-remainders-can-one-residue-contain), using the radius $B\sqrt k$ and dimension at most $k$, gives

~~~math
       \ln F\le4\pi\mathrm e\,s B^2 k e^{-2s}
                              -2k\ln(1-e^{-2s})
                    \le200 k B^2 T e^{-2T}.
~~~

This proves (1).

## Different changes of the same parity

For each retained change with small rate take any reduced $`\beta_j`$ as above. Along each parity of $j$ its degree is larger than all the earlier degrees for sufficiently large $j$, since $`l>n_{j-2}`$. Reduced units of distinct degrees have disjoint conjugate line orbits. Indeed equality of two nonzero powers after clearing torsion would force the conjugates to generate the same field. Thus the [alternating group argument](independent-alternating-actions-across-changes-of-minimizer.md#a-block-separated-from-all-other-fields-of-bounded-degree) applies over the compositum of all the earlier splitting fields of the same parity. Every conjugate of $`\beta_j`$ has degree at least

~~~math
                \frac{c r}{(\ln r)^{36}}
                    \gg\frac{n_{j-1}}{j^{82}}
~~~

over that compositum. If the switch sum diverges, one parity alone has divergent sum. This gives a sequence satisfying both the progression estimates at the original primes and the simultaneous field restriction.
