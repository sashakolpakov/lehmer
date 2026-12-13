# Shared selectors for biased binary packets at one prime

Let $m=\lceil\log_2p\rceil$, $x\in\mathbb F_p^\times$ of order $>\sqrt p$, $u$ the fair binary collision probability, $E=-\ln u$ and $h=E/m$. Use the full double-width plateau polynomial of degree $d\ge1$, its original-width remainder matrix $A$, $G=AA^\top$ and $V=G^{-1/2}A$. Write $v_j$ for its columns and $T=\sum_{|I|=d}|\det V_I|$. At every sufficiently large prime and sufficiently small $h$ there is **one** table on the original $m$ positions with the following properties.

* A public packet index and exactly $d$ selectors control all output bits. Each original position accesses only its packet index and the selector for its own color. The total number of control states is at most $\exp(C E)$.
* The actual prime-field endpoints emitted by the table form a subset of $S_m(x)$ with logarithmic cardinality at least
$$
  E+\ln T-\frac d2\ln(E/d)-C d
  \ \ge\ E+\frac d2\ln[d/(hE)]-C'd .                               \tag{1}
$$
* Each color also offers two complementary original bit patterns. The squared determinant of their $d$ native displacements, averaged over unweighted tables, is exactly $(d!/d^d)\det G$. At least $1/7$ of this normalized determinant weight lies on tables achieving (1).

The constants are absolute. The second inequality of (1) and the first cardinality bound on the unrestricted binary support were proved by the [biased-packet argument](issue359-biased-packets-of-one-original-binary-word.md). Here one common random table, with the designated complementary displacements and the stated control budget, realizes the packet count. When $hE/d\to0$ the excess above $E$, divided by $d$, tends to infinity.

## The centers and the table

Set $\delta=\sqrt{d/E}$ and $\mathcal Z=\sum_j[-v_j/2,v_j/2]$. The plateau gives $d\ll E/\ln(2+1/h)$, so take $h$ small enough that $E/d\ge8$. Let $\Gamma=V\{w\in\mathbb Z^m:\sum w_jx^j=0\pmod p\}$. Choose a maximal family $\mathcal C\subset\delta\mathcal Z$ of centers pairwise at quotient distance $>4\sqrt d$ modulo $\Gamma$. With $M=|\mathcal C|$,
$$
 (8 e\sqrt{2\pi e})^{-d}\delta^d T\le M
 \le (1+1/(4\sqrt h))^d.                                          \tag{2}
$$
For the lower bound use the packing proof in the cited packet argument with radius $4\sqrt d$. In detail, $\mathrm{vol}(\delta\mathcal Z)=\delta^dT$, and all centers have norm at most $\delta\sqrt m/2$. A covering ball about a lattice translate of a center need only use translations of length at most $\delta\sqrt m+4\sqrt d\le5\sqrt{d/h}$. The weakly stable lattice bound there gives at most $(2e)^d$ such translations for all small $h$ (use Gaussian scale squared $25\pi/h$ and the plateau slope $\gg1/h$). A ball of radius $4\sqrt d$ has volume at most $(4\sqrt{2\pi e})^d$. For the upper bound the ordinary Euclidean radius-$2\sqrt d$ balls about the centers are disjoint inside a ball of radius $2\sqrt d+\delta\sqrt m/2$. In particular $\ln M=O(E)$. The geometric interior-minor estimate in the cited proof gives $\ln T\ge(d/2)\ln(1/h)-O(d)$.

Put $q=2\lceil\exp(3E/d)\rceil$. For $c\in\mathcal C$ choose probabilities $p_j$ with $|2p_j-1|\le\delta$ and $\sum_j v_j(p_j-1/2)=c$. Round each $p_j$ to one of its two neighboring multiples of $1/q$ (using itself at a grid point). There is a deterministic choice $\tilde p_j=k_j(c)/q$ with
$$
 |2\tilde p_j-1|\le2\delta,\qquad
 \left\|\sum_j v_j(\tilde p_j-p_j)\right\|\le\sqrt d/(2q).
$$
Indeed independent rounding with the prescribed means has total expected squared vector error at most $\sum_j\|v_j\|^2/(4q^2)=d/(4q^2)$; also $2/q\le\delta$. Fix such choices for all centers before drawing any random data.

Independently at each site choose a uniform color $c_j\in[d]$, a uniform permutation $\pi_j$ of $[q]$, and a fair sign $\sigma_j$. An ordinary selector vector $a\in[q]^d$ produces at site $j$ the bit $\mathbf 1\{\pi_j(a_{c_j})\le k_j(c)\}$. Two extra selector symbols for each color produce instead $(1+\sigma_j)/2$ and $(1-\sigma_j)/2$ on all its sites, independently of $c$. Thus the $d$ complementary displacements are the columns $v'_i=\sum_{j:c_j=i}\sigma_j A_j$, where $A_j$ denotes the $j$th column of $A$. There are at most $M(q+2)^d$ control states, with logarithm $O(E)$ by (2).

Weight the table by $f^2=\det[v'_1,\ldots,v'_d]^2$ and normalize. Conditional on its colors, expansion of the determinant and independence of the signs give
$$
 \mathbb E_\sigma f^2=\sum_{|I|=d}(\det A_I)^2\,
     \mathbf 1\{\text{all colors occur on }I\}.
$$
Averaging colors gives $\mathbb E f^2=(d!/d^d)\det G$ by Cauchy–Binet. For observables of the ordinary options the signs integrate out. Under the weighted law one can first choose $I$ with probabilities $(\det A_I)^2/\det G$, force a uniform permutation of the $d$ colors there, and independently color all other sites as before. The private permutations $\pi_j$ remain independent and uniform.

## Collisions and occupancy with shared selectors

Fix a center. Given the table, use independent uniform ordinary selectors and denote their modular output law by $\mu_c$. For any fixed selector vector, integrating the private permutations makes its bits independent Bernoulli with means $\tilde p_j$, even with the colors fixed. The centered native vector $V(B-\mathbf1/2)$ has mean within $\sqrt d/(2q)$ of $c$ and covariance at most $I_d/4$. Thus the expected ordinary selector mass in the native ball of radius $2\sqrt d$ about $c$ is at least $3/4$.

For a pair of fixed selector vectors let $\lambda$ be the fraction of the $d$ coordinates in which they agree. Condition on the forced sites $I$, their colors and their contributions. At every other site the two arguments of the private permutation are identical with probability $\lambda$; otherwise they are distinct. At a site of threshold $q\tilde p$, drawing two distinct arguments without replacement gives either particular signed difference with probability $q\tilde p(1-\tilde p)/(q-1)$. The two-word differences are independent across the remaining sites. Their local characteristic functions therefore have the form $\cos^2\theta+s_j\sin^2\theta$, with
$$
 \rho=\frac{q\lambda-1}{q-1},\qquad
 s_j=(2\tilde p_j-1)^2+[1-(2\tilde p_j-1)^2]\rho.
$$
In absolute value every factor is at most $\cos^2\theta+s_*\sin^2\theta$ with $s_*=\min(1,|\rho|+4d/E)$. Fourier inversion bounds the probability of any prescribed shift by the average of the product of these upper bounds. The Boolean noise estimate gives at most $u_{\rm rest}^{(1-s_*)/(1+s_*)}$, where $u_{\rm rest}$ is the original fair collision on sites outside $I$: the average is the noise stability of the fair endpoint partition, and Bonami–Beckner followed by interpolation gives this exponent. Removing $d$ sites costs $u_{\rm rest}\le 2^d u$, since simultaneous equality of the two bits on $I$ has probability $2^{-d}$. Consequently the conditional collision bound is at most $\exp[-E+d\ln2+8d+2E|\rho|]$, uniformly over forced-site contributions.

For two independent uniform selector messages $d\lambda$ is binomial with parameters $(d,1/q)$. Since $|\rho|\le(q\lambda+1)/(q-1)$,
$$
 \mathbb E e^{2E|\rho|}
 \le e^{2E/(q-1)}
 \left(1+\frac{\exp(2Eq/[d(q-1)])-1}{q}\right)^d
 \le e^{2d}.
$$
Here $2E/(q-1)\le d$, $q\ge3$ and $\ln q\ge3E/d$. It follows under the normalized determinant law of tables that
$$
                 \mathbb E\sum_z\mu_c(z)^2\le e^{-E+11d}.          \tag{3}
$$
Both the mean mass in the ball and (3) hold for each fixed center under the very same law. With probability at least $1/4$, its mass is at least $1/2$ and its conditional collision is at most $4e^{-E+11d}$, by Markov applied to the collision and to the mass outside the ball. On that event Cauchy–Schwarz counts at least $e^{E-11d}/16$ distinct modular endpoints emitted inside the ball. Shared residues across two such balls would give original words whose projected difference belongs to $\Gamma$, contrary to their strict quotient separation. The expected number of good centers is at least $M/4$, so with probability at least $1/7$ at least $M/8$ are good. Thus one fixed table emits at least $M e^{E-11d}/128$ distinct original endpoints. Substitution of (2) proves (1).

The table encodes all these outputs using the original positions. Its packet index is shared across colors, and within each packet the colors select their options independently. The selectors take values in a finite alphabet; their private tables are fixed after selection and can depend on the mark. The resulting word law is a mixture over packets and shared selectors. Its bits need not be independent fair bits, so (1) is a support lower bound and does not raise the original fair collision entropy $E$. A new application of the geometric-word inverse at that larger support exponent would still require a collision estimate for the original fair law.

