# Decoding an ordinary binary tag and a signed endpoint from their product

Write $A_b(x)$ for the distinct sums of subsets of $1,x,\ldots,x^{b-1}$, including zero, and $`D_m(x)=(A_m(x)-A_m(x))\setminus\{0\}`$. For an integer $N\to\infty$ take positive $b,m\le N$ and set
```math
 L=M=\lceil\sqrt{\log N}\rceil,\qquad j=m+\lceil(\log N)^2\rceil.
```
A tag, indexed by an endpoint $f\in A_b(x)$ and $0\le l<L$, has value
```math
     F_{f,l}=x^l+x^j(f+x^{b+M}).
```
It is an ordinary subset sum of width $j+b+M+1$: its low monomial, its variable word, and its top monomial occupy disjoint sites. Consider the single field element $F_{f,l}d$ for an address $(f,l,d)\in A_b(x)\times[0,L)\times D_m(x)$. Let $R$ be the cardinality of the set of nonzero outputs divided by the number of addresses. This ratio also measures the size of the union of the multiplicative translates of $D_m$ relative to the sum of their sizes, counting every tag index once.

At every fixed nontorsion algebraic unit $\beta$, let $u$ count its unit-modulus embeddings with their real dimensions and put $H=\log M(\beta)$. Uniformly in the displayed $b,m$, for all sufficiently large $N$,
```math
                        1-u/L\le R\le 1 .
```
In fact for each $f$ at most $u$ low monomials need be discarded. Across **all** the remaining tags, a single nonzero product determines $f,l,d$ simultaneously. Among the original addresses the fraction with an output shared with any other address, or equal to zero, is at most $2u/L$. All conclusions hold after reduction at every degree-one prime of sufficiently large residue characteristic $p$, provided $(j+b+M+m)H+O_\beta(\log N)<\log p$, where the implicit upper error can be taken with a fixed sufficiently large positive constant. In particular $N=\lfloor C\log p\rfloor$ and $3CH<1$ suffice for all $b,m\le N$.

## Size and coprimality of the ordinary tags

At each expanding place, the modulus of $\beta^{b+M}$ dominates the geometric-series word bound for $f$ by a factor tending to infinity; hence the modulus of $F_{f,l}$ is comparable to $|\beta|^{j+b+M}$ there. At a contracting place the modulus of $\beta^l$ is at least $\exp(-O_\beta(L))$, while the remaining part has modulus $O_\beta(|\beta|^j)$ uniformly in $b$. Thus the tag modulus is at least $\exp(-O_\beta(L))$ there.

At a neutral conjugate $z$, the $L$ points $z^l$ have minimum separation at least $\exp(-O_\beta(1+L))$. Indeed $\beta$ is nontorsion and the integral norm of $1-\beta^a$ is nonzero for $1\le a<L$; its other local factors have product at most $2^{[K:\mathbb Q]}e^{LH}$ with $K=\mathbb Q(\beta)$. Consequently, for each $f$ at most one $l$ at each such conjugate gives $|F_{f,l}(z)|$ below half this separation, where $f$ is evaluated at that embedding. Keeping all other choices gives
```math
                \log|N_{K/\mathbb Q} F_{f,l}|\ge (j+b+M)H-O_\beta(L+1).
```

Let $F_{f,l},F_{g,h}$ be two distinct retained addresses in their first two entries, and suppose $h\ge l$, $a=h-l$. Their common ideal divisor divides
```math
  \beta^a(f+\beta^{b+M})-(g+\beta^{b+M})
   =(\beta^a-1)\beta^{b+M}+\beta^a f-g ,
```
by taking $\beta^a F_{f,l}-F_{g,h}$ and using invertibility of $\beta$. This element is nonzero: for $a=0$ the endpoints differ, and for $a\ge1$ at a fixed expanding conjugate $z$ the high term is at least $(1-|z|^{-1})|z|^{a+b+M}$ whereas the remaining terms are $O_\beta(|z|^{a+b})$. The log absolute norm of this difference is at most $(b+M+a)H+O_\beta(\log N)$. This follows from the word bounds at expanding and contracting places and a bound $2b+2$ at neutral places. After removing the gcd ideal, each of the two tags has ideal norm at least $\exp(jH-O_\beta(L+\log N))$.

If $F_{f,l}d=F_{g,h}e$ with $d,e\in D_m$, one reduced tag ideal must divide the nonzero ordinary difference $d$ and the other must divide $e$. Both differences have log absolute norm at most $mH+O_\beta(\log N)$. Since $j-m\ge(\log N)^2$, this is impossible for large $N$ at this fixed source. The same retained tag with different $d$ gives distinct outputs by cancellation. Thus all retained addresses give different nonzero products. Each deleted address can contaminate at most one of those retained outputs. This gives both fraction estimates, even when the deleted tags have coincident values.

Each product is represented by a polynomial of degree less than $j+b+M+m+1$ with coefficient sum in absolute value at most $(b+2)m$. The difference of two such products has log absolute norm, when nonzero, at most $(j+b+M+m)H+O_\beta(\log N)$. The same bound controls equalities of endpoints and signed differences. This proves the claimed transfer of the address and output counts.

## A collision criterion entirely in the prime group

Take $b=m=N=\lfloor C\log p\rfloor$ and high order $`\mathop{\mathrm{ord}}_p(x)>p^{1/3}`$. Lehmer's conjecture is equivalent to the existence of constants $C>0$, $0<\epsilon<1$ such that every sufficiently large eligible mark satisfies $R\le1-\epsilon$. Indeed under Lehmer one can choose $C$ such that $|A_N(x)|>p^{2/3}$ for every such mark. This is the single-multiplier case of the long-width binary growth bound. Since $|D_N|\ge |A_N|-1$, there are more than $L p^{2/3}(p^{2/3}-1)$ addresses and only $p-1$ nonzero outputs, so $R=o(1)$ uniformly. Conversely if Lehmer fails there is a fixed nontorsion unit with $3CH<1$. At arbitrarily large degree-one reducing primes its order exceeds $p^{1/3}$, and the theorem gives $R\to1$ at those marks. [Long-width ordinary support under the gap](../../solved-conjectures/research/lehmer-mahler-measure/one-binary-collision-tests-the-mahler-gap.md#why-a-positive-gap-forces-both-collisions) · [High-order reductions](which-position-permutations-preserve-all-ordinary-binary-collisions.md#descent-and-the-prime-criterion)

At the natural width the same equivalence holds in the alternative form: there exist $c,\epsilon>0$ such that every sufficiently large high-order mark has $|A_N(x)|\ge e^{cN}$ or $R\le1-\epsilon$, where $N=\lfloor\log_2p\rfloor$. The all-prime ordinary-support criterion gives the forward implication. For the converse one can take a fixed source with $H<\min(c,(\log2)/3)$ and use the ordinary archimedean upper bound at its large reducing primes. The missing estimate here is a positive uniform fraction of identifications in this concrete product map whenever ordinary support is slow. [All-prime support criterion](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#consequence-for-the-gap)

## Replacing the low monomial by a full independent binary word

Let $a,b,m\le N$, $a\ge cN$ for fixed $c>0$, and write $s=\lceil(\log N)^2\rceil$. Use $M=a+s$, $j=m+2a+s$ and the tags
```math
                    F_{v,f}=v+\beta^j(f+\beta^{b+M}),
              \qquad (v,f)\in A_a\times A_b .
```
All tags are ordinary words. At every fixed non-torsion unit, after deleting at most $N^{O_\beta(1)}$ choices of $v$ for each $f$, **all** the products $F_{v,f}d$ over remaining pairs and $d\in D_m$ are different and nonzero. The deleted fraction is exponentially small in $N$ at the fixed source: if $|z|>1$ is an expanding conjugate, one bit every $k$ places with $|z|^k\ge2$ is dissociated by the largest differing position. Thus $|A_a|\ge2^{\lfloor a/k\rfloor}$. As above at most twice the deleted fraction of the full addresses have an ambiguous or zero output. Transfer holds under the same total-width condition with these $j,M$.

Here is the box estimate used for the proof. Fix a center on the contracting and unit-circle coordinates, with respective moduli bounded by $O_\beta(1)$ and $O_\beta(N)$. For a variable $v\in A_a$, the number for which the product of its coordinate distances to the center, with complex pairs counted twice, is at most $B$, where $e^{-O_\beta(N)}\le B\le1$, is
```math
                \ll_\beta N^{O_\beta(1)}(1+e^{aH}B).
```
Indeed cover these distances by dyadic intervals up to the indicated word bounds. For a distance smaller than $B N^{-C}$, truncate it upwards to $B N^{-C}$ before binning. With $C$ larger than a fixed constant depending on the degree, any truncation keeps the product below $O_\beta(B)$ since all the other distances are at most $O_\beta(N)$. There are polynomially many tuples of intervals, each defining a translated box of product of radii $O_\beta(e^{aH}B)$ after imposing the usual expanding-coordinate bounds. Packing by the nonzero integral norm of differences proves the estimate. [Norm packing for word boxes](sieving-divisors-of-ordinary-binary-words-in-two-independent-blocks.md#the-distribution-on-binary-words)

Apply this at the center $-\beta^j(f+\beta^{b+M})$ with $B=e^{-aH}$. At the neutral embeddings the center is $O(b+1)$ and at contracting embeddings it is bounded. The fixed top guard supplies expanding-coordinate product $\gg_\beta e^{(j+b+M)H}$, even after adding $v$, since $j>a$ and $M\to\infty$. Thus all but polynomially many $v$, also deleting zero, satisfy $\log|NF_{v,f}|\ge(j+b+M-a)H-O_\beta(1)$.

The gcd ideal of two retained tags $F_{v,f},F_{w,g}$ divides $w(f+\beta^{b+M})-v(g+\beta^{b+M})$. For distinct pairs this difference is nonzero. If it vanishes then $(w-v)\beta^{b+M}=vg-wf$; at expanding places $|w-v|\ll_\beta |\beta|^{a-M}$ in the respective embeddings, by the bounds on $v,w,f,g$. At contracting places $w-v$ is bounded and at neutral places it is $O(a)$. Consequently $|N(w-v)|\ll_\beta e^{(a-M)H}(1+a)^u<1$, so $w=v$ and then $g=f$ because $v\ne0$. The nonzero gcd witness has log norm at most $(a+b+M)H+O_\beta(\log N)$. Removing the gcd leaves each tag with ideal norm at least $\exp((j-2a)H-O_\beta(\log N))$. This exceeds the norm of every signed payload and proves the claimed decoding.

## A shorter word when the ordinary support has full entropy

Suppose $h(\beta)=H$, so $|A_a|\ge e^{aH}$ and $|A_b|\ge e^{bH}$ at all widths. For $cN\le a\le b\le N$, $m\le N$, the same construction works with
```math
                   M=s,\qquad j=m+a+s .
```
Now all but an $O_\beta(\exp(-c_\beta s))$ fraction of uniformly chosen $(v,f)$ can be kept. Thus a simultaneous choice of three ordinary or signed messages of respective widths $a,b,m$ is recoverable from a single product for a fraction tending to one. The polynomial giving that output has degree less than $2m+a+b+2s+1$, and all the tags still lie in an ordinary binary set.

To verify this, put $P=\beta^{b+M}+f$. Its expanding product is $\gg_\beta e^{(b+M)H}$ by top-term dominance. With the center $-\beta^{b+M}$ and threshold $B=e^{-MH/8}$, the nonexpanding box estimate above shows that apart from an exponentially small fraction, $\log|NP|\ge(b+M)H-MH/8-O_\beta(1)$. Likewise for each $f$ apply the estimate to $v$ at the center $-\beta^jP$: the expanding product of $v+\beta^jP$ dominates as before. With the same error fraction,
```math
                      \log|NF_{v,f}|\ge(j+b+M)H-MH/8-O_\beta(1).
```
In both applications one divides the box count by $|A_a|$ or $|A_b|$ and absorbs polynomial factors into the exponential decay. Discard $v=0$ as well.

For independent uniform $v,f$ with $v\ne0$, the probability that the common ideal divisor of $v,P$ has norm at least $e^{MH/2}$ is $O_\beta(e^{-c_\beta M})$. For an ideal $I$ its divisibility probabilities are bounded by $C_\beta(1+e^{aH}(1+a)^u/NI)/|A_a|$ and $C_\beta(1+e^{bH}(1+b)^u/NI)/|A_b|$ respectively, the second from packing a translated ideal coset for $f$. Any possible $I$ has $NI\le|Nv|\le C_\beta e^{aH}(1+a)^u$. Since $a\le b$, both bounds are at most $N^{O_\beta(1)}/NI$. Sum their product over $NI\ge e^{MH/2}$ using $\sum_I(NI)^{-3/2}<\infty$ by the Euler product of the Dedekind zeta function (at most $[K:\mathbb Q]$ prime ideals over each rational prime). This gives the asserted decay after discarding the polynomial factor.

For any retained pair let $I=\gcd((v),(P))$. A different pair giving the same projective ratio would satisfy $q=w/v=(g+\beta^{b+M})/P$. Then $(q-1)I$ is integral because both $(q-1)v$ and $(q-1)P$ are integral. Also $|N(q-1)|=|N(g-f)|/|NP|\le e^{-7MH/8+O_\beta(\log N)}$. Since $NI<e^{MH/2}$, the norm of $(q-1)I$ would be strictly between zero and one unless $q=1$. Therefore the retained ratios are all different. The previous gcd witness is nonzero, and after dividing by its ideal the log norm left in either tag is at least $(j-a)H-MH/8-O_\beta(\log N)>mH+O_\beta(\log N)$. The same divisibility argument proves unique outputs.
