# Testing primitive factorizations with an arbitrarily slowly growing size limit

Fix in advance any function $f(n)\to\infty$, however slowly. If Lehmer's conjecture fails, there are nontorsion algebraic units $\alpha_j$ and finite signed templates $V_j$ with the following property. For each $j$ a positive-density set of primes admits a root $y$ of the minimal polynomial of $\alpha_j$ of order greater than $p^{1/3}$. At every sufficiently large such prime put $n=\lfloor\log_2p\rfloor$, $K=|S_n(y)|$, and $D=\ln(n/\ln K)$. Repeating the same template $V_j$ on consecutive disjoint intervals gives one signed word $W$ for which

```math
  |\mathop{\mathrm{supp}}W|\ge (1-o_j(1))n,\qquad
  \ln\#\{\text{primitive factorizations of } W
            \text{ with all parts of size at most } f(n)\}
      \ge (1-o_j(1))nD .
```

Here $\ln K/n\to0$ across the stages, and the lower bound only counts factorizations entirely inside the repeated intervals. The onset in the prime and the positive density may depend on $j$. This differs from bounds at a previously specified sequence of prime multipliers. It uses the freedom to take the reducing primes large after fixing a source.

To prove it, choose units with $H_j=\ln M(\alpha_j)\downarrow0$. Failure gives such units since a nonzero nonunit constant term or a leading coefficient of magnitude at least two already forces Mahler measure at least two for a primitive irreducible polynomial, apart from monomials. For a fixed unit, subadditivity of $\ln|S_N(\alpha)|$ gives a limiting rate $h_\alpha$. It is positive by using an expanding conjugate and binary digits at exponent spacing $\lceil\ln2/\ln|\sigma\alpha|\rceil$. Also $h_\alpha\le H$ by counting the order lattice in a conjugate box of volume at most $e^{NH+O_\alpha(\ln N)}$. Thus $D_j=\ln(1/h_{\alpha_j})\to\infty$.

For any fixed $\lambda\ge1$, the fixed-layer branching argument gives, on native lists with $h=(\ln |S_N|)/N\to0$, a template occupying $(1-o(1))N$ sites with log factorization count at least $(1-1/(2\lambda)-o(1))N\ln(1/h)$. Its proof over characteristic zero uses the uniform fixed-arity completion bound for the powers of a nontorsion number. Alternatively apply the prime version at one sufficiently large faithful reducing prime for each source. Choose the native widths so large that their rates are within relative $o(1)$ of $h_{\alpha_j}$. By successively taking $\lambda=1,2,\ldots$ and choosing a diagonal subsequence, obtain finite templates with log counts at least $(1-o_j(1))|V_j|D_j$, where $|V_j|$ denotes physical width. [Fixed-layer proof and branching corollary](https://github.com/1337isnot1337/solved-conjectures/pull/1332) · [Uniform completion bound](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md)

There is a positive-density set of completely split primes at each fixed source by Chebotarev. Deleting primes at which any reducing root has order at most $p^{1/3}$ costs density zero. In a dyad $[X,2X]$ such a prime divides one of the nonzero norms of $\alpha^t-1$ for $t\le(2X)^{1/3}$. Their product has logarithm $O_\alpha(X^{2/3})$ by the embedding bound. At all sufficiently large reducing primes the ordinary binary equality partition agrees with the native one, since the norm of a nonzero signed difference is at most $n^{[\mathbb Q(\alpha):\mathbb Q]}e^{(n-1)H}<p$ with $H<\ln2$. The same bound preserves primitiveness of every template part. Hence $D\to D_j$ as $p\to\infty$ at the fixed source.

At that stage take the primes sufficiently large that $f(n)\ge |V_j|$ and that discarding the last incomplete interval costs $o_j(1)n$ sites. Independent choices of a decomposition in each complete copy give distinct unordered factorizations because restriction to a copy recovers its decomposition. Their logarithms add. This proves the claim for the preassigned function $f$.

Consequently an absolute exponential upper bound $C^n$ on these counts at all eligible multipliers on a density-one prime set would prove Lehmer, even if it were established only for an arbitrarily slowly diverging size limit. It would suffice to establish this upper bound only at marks with $\ln K/n$ below a fixed positive threshold, since the source rates tend to zero. A bound with an uncontrolled base depending on the size limit leaves this criterion open.
