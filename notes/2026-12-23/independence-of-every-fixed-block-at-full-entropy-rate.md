# Independence of every fixed block at full entropy rate

## Two tests with a translation by one

Let $\alpha$ be a nontorsion algebraic unit, $`O=\mathbb Z[\alpha]=\mathbb Z[\alpha,\alpha^{-1}]`$ and $H=\ln M(\alpha)$. Use independent fair bits $`\epsilon_j`$ indexed by all integers. Write

~~~math
    X_A=\sum_{j\in A}\epsilon_j\alpha^j,\qquad
    A_n=[-n,n]\cap\mathbb Z,\qquad
    \nu_{n,D}=\mathop{\mathrm{law}}(X_{A_n\setminus D}),\qquad
    \nu_n=\nu_{n,\varnothing}.
~~~

Let $h$ be the Shannon entropy rate of the consecutive sums in nats. For a law $\nu$ on $O$ denote by $`\tau_t\nu`$ its translate by $t$ and use total variation distance $`\|\nu-\rho\|_{\rm TV}=\tfrac12\sum_y|\nu(y)-\rho(y)|`$.

**Theorem.** The following conditions are equivalent.

1. $h=H$.
2. $`\|\nu_n-\tau_1\nu_n\|_{\rm TV}\to0`$.
3. $`\|\nu_{n,\{0\}}-\tau_1\nu_{n,\{0\}}\|_{\rm TV}\to0`$.
4. For every fixed finite $D\subset\mathbb Z$ and every $t\in O$,

~~~math
               \|\nu_{n,D}-\tau_t\nu_{n,D}\|_{\rm TV}\to0 .           \tag{1}
~~~

5. Every fixed block of bits becomes independent of the observed total, in the sense that for every finite $D$,

~~~math
            \mathsf I(\epsilon_D;X_{A_n})\longrightarrow0 .           \tag{2}
~~~

These conditions also characterize triviality of the completed field

~~~math
      \mathcal G=\bigcap_{n\ge1}\mathcal F_n,\qquad
      \mathcal F_n=\sigma(X_{A_n},\epsilon_j:j\notin A_n),
~~~

where the fields in the intersection are completed. The main step is that invariance of the full sum under translation by one implies triviality of $\mathcal G$. Simply deconvolving a fair bit can fail at characters taking the value $-1$ on its generator. A finite group action below rules out the corresponding obstruction on the two-sided tape.

## From full entropy to invariance of the sum

One always has $h\le\min(H,\ln2)$. Also $H\ne\ln2$ since the Mahler measure is the absolute value of a product of algebraic units, itself a unit. Thus $h=H$ implies $h\lt\ln2$. By the [zero-variance theorem](when-the-information-variance-per-bit-vanishes.md#an-exact-alternative-at-every-algebraic-unit) the variance per bit is zero. The [translation conclusion (6)](when-the-information-variance-per-bit-vanishes.md#all-finite-translations-are-attainable) there gives condition 2.

Assume now just condition 2. For every fixed $t\in O$ put

~~~math
      d_n(t)=\|\nu_n-\tau_t\nu_n\|_{\rm TV}.
~~~

Then $`d_n(t)\to0`$. Indeed at a single power $`t=\alpha^j`$, the subinterval centered at $j$ of radius $`n-|j|`$ gives $`d_n(t)\le d_{n-|j|}(1)`$ for $`n\ge|j|`$, by scaling and convolution with the independent remainder. Use the triangle inequality for integer combinations of the powers. In particular every $t$ is attainable by finitely many bit changes almost surely. The probability it is attainable inside $`A_n`$ is at least $`1-d_n(t)`$, and these events increase with $n$.

## An action on the limiting field

A finite flip changes a prescribed finite set of signs on the tape and preserves the product probability. The completed field $\mathcal G$ consists exactly of the events invariant almost surely under replacements of finitely many bits preserving the sum. Indeed an event in $\mathcal G$ can be read from each $`\mathcal F_n`$, so any such change in $`A_n`$ preserves it up to null sets. Conversely, fixing the exterior bits, invariance makes the event constant on the finite fibers of the interior sum, for almost every exterior. This gives measurability for every $n$. We may discard the images under all finite flips of any exceptional null sets, since the flips form a countable group.

For each $t\in O$ let $`S_t`$ select a replacement adding $t$, taking the first that works in an enumeration of finite flips. This is defined almost surely, and preimages of null sets are null. For $E\in\mathcal G$ the event $`S_t^{-1}E`$ does not depend modulo null sets on the selection. Two replacements with the same increment differ by a finite change preserving the sum. The same observation shows that $`S_t^{-1}E`$ belongs to $\mathcal G$, by starting at any two tapes differing by such a change. Composing replacements adds increments. In particular $`S_{-t}`$ acts as the inverse on this field.

To check preservation of probability let $`E_{t,n}`$ be the event that $t$ can be added inside $`A_n`$. For this event use a replacement inside that interval. Conditioning on the exterior and summing over interior totals yields

~~~math
   \mathbb E[\mathbf 1_{E_{t,n}}\,\mathbf 1_E(S_t\epsilon)]
       =\mathbb E\left[\mathbf 1_E(\epsilon)
             \frac{\nu_n(X_{A_n}-t)}{\nu_n(X_{A_n})}\right].
~~~

Indeed a target total $y$ in the support receives weight $`\nu_n(y-t)`$, including zero if there is no source. The distance of the ratio from one in $`L^1`$ is at most $`2d_n(t)`$, and $`\Pr(E_{t,n})\to1`$. Thus $`U_t f=f\circ S_t`$ defines a unitary action on $`L^2(\mathcal G)`$.

An important consequence of local attainability is

~~~math
                U_{\alpha^j}f\to f\quad\text{in }L^2
                       \qquad (|j|\to\infty).                        \tag{3}
~~~

To see this, first take an indicator $f$ in this field. Given $\eta>0$, choose a radius $R$ with $`\Pr(E_{1,R})>1-\eta`$. By shifting, with probability greater than $1-\eta$ we can realize $`\alpha^j`$ inside $[j-R,j+R]$. Use this realization on the success event and the original selection otherwise. Such a bounded-window realization uses one of at most $`2^{2R+1}`$ fixed flips. Approximate $f$ by a finite cylinder indicator $g$ with error probability less than $`\eta/(1+2^{2R+1})`$. At large $`|j|`$ the cylinder uses no bits in the window. On success the original and changed tapes agree on $g$, and the union bound over the fixed flips bounds the probability of an approximation error on either tape by $\eta$. Hence $`\Pr(U_{\alpha^j}f\ne f)\le2\eta`$. This proves (3) for indicators and hence by unitarity for all $f$.

## Eliminating a finite factor

For a finite set $D$ and pattern $b$ on it write

~~~math
        q_b=2^{|D|}\Pr(\epsilon_D=b\mid\mathcal G),\qquad
        t_b=\sum_{j\in D}b_j\alpha^j .
~~~

Starting with the zero pattern and replacing it by $b$ adds $`t_b`$. Testing against any bounded function in the field and using preservation of probability gives $`q_b=U_{-t_b}q_0`$. Averaging over $b$ now gives

~~~math
         \prod_{j\in D}(I+U_{-\alpha^j})(q_b-1)=0                    \tag{4}
~~~

first at $b=0$, then for all patterns by commutation. These centered projections span a dense subspace of $`L^2_0(\mathcal G)`$, since finite cylinders span a dense subspace before projection.

Suppose $\mathcal G$ is nontrivial. For a rational subspace $W$ of $\mathbb Q(\alpha)$ write $`\Lambda_W=W\cap O`$. Choose $W$ of maximum dimension for which some positive integer $m$ makes the field $\mathcal A$ of $\mathcal G$-events invariant under $`m\Lambda_W`$ nontrivial. The zero subspace is available initially. All fields of invariants here are preserved by all translations, by commutation.

The subfield invariant under $`\Lambda_W`$ itself is trivial. Otherwise its orthogonal projection, commuting with every $`U_t`$, is nonzero on some $`q_b-1`$. Apply (4) to that projection. Just before the first factor that gives zero in the successive application of the factors, we have a nonzero centered function $f$ fixed by $`\Lambda_W`$ with $`U_{\alpha^j} f=-f`$ for some $j\in D$. Necessarily $`\alpha^j\notin W`$. But $f$ is fixed by $`\Lambda_W+2\mathbb Z\alpha^j`$. This subgroup has finite index in $`\Lambda_{W+\mathbb Q\alpha^j}`$ because both are full lattices of the same rank there. It therefore contains an integer multiple of the latter lattice, contradicting maximality.

It follows that the finite group $`\Lambda_W/m\Lambda_W`$ acts ergodically on $\mathcal A$. Every positive-probability event in $\mathcal A$ has measure at least the reciprocal group size, since its translates cover almost surely. Hence $\mathcal A$ is finite atomic modulo null sets. The translations $`U_t`$ permute its atoms. By (3) each atom must be fixed by every sufficiently large positive power $`\alpha^j`$, since a nontrivial permutation of an atom has a positive minimum distance from it. Consecutive powers of length $\deg\alpha$ span $O$ over the integers, even after any shift since $\alpha$ is a unit. Thus every translation acts trivially on $\mathcal A$. This contradicts ergodicity of the finite group on a nontrivial field and proves that $\mathcal G$ is trivial.

## Conditioning and arbitrary finite changes

By independence of the exterior, the posterior of $`\epsilon_D`$ given $`\mathcal F_n`$ is its posterior given $`X_{A_n}`$ once $`D\subset A_n`$. By reverse martingale convergence, triviality of $\mathcal G$ implies (2), using bounded continuity of entropy on the finite alphabet. The converse follows by the same argument and cylinder density.

In particular the conditional laws of the full sum given $`\epsilon_D=b`$ approach $`\nu_n`$ in total variation, uniformly over the finitely many patterns. More precisely, for $`D\subset A_n`$ write $`e_n(D)=\|\nu_{n,D}-\nu_n\|_{\rm TV}`$. Pinsker's inequality applied to the divergence at the zero pattern gives

~~~math
    e_n(D)\le\sqrt{2^{|D|-1}\mathsf I(\epsilon_D;X_{A_n})},\qquad
    \|\nu_{n,D}-\tau_t\nu_{n,D}\|_{\rm TV}\le2e_n(D)+d_n(t).           \tag{5}
~~~

To check the implication from (2) alone to (1), first take $`D=\{0\}`$. Both $`\nu_{n,D}`$ and $`\tau_1\nu_{n,D}`$ are conditional laws and approach $`\nu_n`$, proving condition 3. This implies condition 2 by convolution with the omitted bit, so all $`d_n(t)`$ tend to zero. Now (5) gives (1). In particular one may replace the deleted bits by an arbitrary fixed $O$-valued perturbation $Z$ independent of the remaining bits. Even the joint law of $Z$ and $`X_{A_n\setminus D}+Z`$ approaches $`\mathop{\mathrm{law}}(Z)\otimes\nu_n`$ in total variation, by averaging the bound $`e_n(D)+d_n(Z)`$ over $Z$.

Finally condition 3 implies $h=H$. For a fair bit read through conditional laws $`\rho_0,\rho_1`$, its mutual information with the reading is at most $`(\ln2)\|\rho_0-\rho_1\|_{\rm TV}`$. Indeed disclose whether the sample came from the common part of the two laws or the residual part, choosing with probabilities independent of the bit. Only the residual part can convey information. Thus condition 3 implies vanishing information about the central bit. By the [variance upper bound and two-sided limit (11)](a-single-frequency-lower-bound-on-the-variance-of-representation-counts.md#all-powers-of-a-fixed-unit) the variance per bit is zero. Also $h\ne\ln2$, since equality would imply injectivity at every length by subadditivity, revealing the central bit. The zero-variance theorem gives $h=H$, completing the equivalences.

## Moving deletions and the slope at zero density

Suppose $h=H$. For each fixed integer $k\ge1$ one has

~~~math
    \delta_k(R)=
      \max_{\substack{D\subset A_R\\ |D|\le k}}
            \|\nu_{R,D}-\tau_1\nu_{R,D}\|_{\rm TV}\to0 .             \tag{6}
~~~

Otherwise take a violating sequence with $R\to\infty$ and pass to a subsequence on which the sets stabilize on each fixed interval. Their local limit has at most $k$ elements. On every fixed smaller interval convolution bounds the larger-distance test by that for the stabilized deletions there. Enlarging this smaller interval gives a contradiction to (1). The same proof works with $1$ replaced by any fixed $t\in O$.

Consequently a bounded number of deletions may move arbitrarily in the word. Translations by boundedly many terms $`t\alpha^i`$, with $t$ from a fixed finite set and the centers $i$ receding from both ends, still have distance tending to zero. For each term apply (6) on a window centered at $i$ by scaling and convolution. Sum the distances by the triangle inequality. This includes arbitrary conditioning on a bounded number of moving interior bits, since any two conditional laws are such translates of the sum with these bits deleted.

More generally let $D$ be a set of erasures in an interval $A$. At each $i\in D$ suppose $[i-R,i+R]\subset A$ and this window contains at most $k$ elements of $D$. Then

~~~math
           \mathsf I(\epsilon_D;X_A)
                   \le |D|(\ln2)\delta_k(R).                         \tag{7}
~~~

Indeed in the chain rule, after conditioning on earlier erased bits the two laws for the next bit differ by $`\alpha^i`$. The unconditioned remainder contains the indicated window with at most $k$ deletions, counting the next bit itself. Apply the fair-bit bound and (6). Each exception to the window hypotheses can instead be charged $\ln2$.

For every unit there is an exact slope. Let $D$ be a fixed finite nonempty set, write $w=\max D-\min D$, and omit its translates by multiples of an integer $s>w$. Write $`h_{D,s}`$ for the remaining entropy rate per original site. The limit along lengths divisible by $s$ exists by subadditivity in blocks and is unaffected by fixed boundary shifts. Put

~~~math
   J_D(R)=\mathsf I(\epsilon_D;X_{[\min D-R,\max D+R]}),\qquad
   J_D=\lim_{R\to\infty}J_D(R).
~~~

Integer intervals here include both endpoints. The limit exists by data processing. Then

~~~math
           J_D\le s(h-h_{D,s})\le J_D(s-w-1).                        \tag{8}
~~~

Indeed the entropy loss at finite length equals the information about the erased bits. It is at least the sum of the individual cluster informations by independence and conditional entropy subadditivity. Each complete cluster contributes at least $`J_D`$ by extending the word on both sides. For the upper bound use the chain rule over erased clusters. After conditioning on previous clusters, the remaining sum still contains the whole cluster in question and a margin of $s-w-1$ on either side, except at the ends. The rest is independent noise. Thus each interior term is at most $`J_D(s-w-1)`$. Ignore end errors of at most $`|D|\ln2`$ per affected cluster in the length limit at fixed $s$.

Consequently $`s(h-h_{D,s})\to J_D`$. For $`D=\{0\}`$ this identifies the slope with the limiting central-bit information, giving

~~~math
        \boxed{\quad h=H\quad\Longleftrightarrow\quad
           \lim_{s\to\infty}s(h-h_{\{0\},s})=0.\quad}               \tag{9}
~~~

The forward implication follows from (2). Conversely vanishing central-bit information already implied $h=H$ above.
