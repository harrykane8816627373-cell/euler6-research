# Pairwise isogeny constraints for the sixth-power equation

Working paper source, round two

Let $x_0^6+x_1^6+x_2^6+x_3^6+x_4^6=f^6$ be a hypothetical primitive positive integer solution with $x_0$ odd. The four parameters $D_{0j}=x_0^6+x_j^6$ are each odd and $1\bmod8$. Write $D_{ij}=d_{ij}h_{ij}^2$ with $d_{ij}$ squarefree. For every pair let $\beta_{ij}$ be the squarefree part of $r^4-r^2s^2+s^4$ after normalizing the pair to coprime integers $r,s$. When the variables differ this class is nontrivial. All of its prime factors are $1\bmod12$.

## Local images and a matrix

For an odd parameter $D=d h^2$ with $d\equiv1\bmod8$ and with every prime factor of $d$ congruent to $1\bmod4$, list the primes $p_i\mid d$ congruent to $1\bmod12$. Write $\ell_p$ for the Legendre symbol in additive notation. The dual two-isogeny Selmer space on $y^2=x^3+d^3$, restricted to classes supported on these $p_i$, is the kernel of a binary matrix. Its off-diagonal entries are $\ell_{p_i}(p_j)$. Its diagonal entries are $\ell_{p_i}(d/p_i)+\eta_{p_i}$, where $(-1)^{\eta_p}=(-1)^{(p-1)/12}3^{(p-1)/4}$ in $\mathbb F_p$. The equations follow from the valuation cases of the two-isogeny quartic, and all other places impose no further conditions on this restricted support.

In particular, $D=2017$ and $D=408241$ have locally soluble plane sextic fibers but their only supported class is the identity. Both sextic fibers have no rational point with all coordinates nonzero. More generally, fix a modulus divisible by $64$, $27$, and all primes from 5 to 399. Chebotarev applied to the compositum of the corresponding cyclotomic field and the splitting field of $T^4-3$ gives a positive-density family of prime parameters with this property. See the [local analysis and full proof](../descent/selmer_matrix.md).

## Compatibility across different fibers

If a prime $p$ divides several $\beta_{0i}$, each ratio $x_i/x_0$ after removing the common $p$-valuation has order 12 modulo $p$. The squares of these ratios have two possible values. Label them by $c_i\in\mathbb F_2$. Then, for two such indices, $p\nmid\beta_{ij}$ and $(\beta_{ij}/p)=(-2/p)^{c_i+c_j}$. The product of the Legendre symbols on a triangle is therefore 1. If all four $\beta_{0i}$ contain $p$, primitivity forces $p\nmid x_0$, and the original equation forces $-3$ to be a sixth power modulo $p$. A finite certificate modulo 13 shows that independent pair representations with compatible residue sums need not satisfy the triangle condition. See the [coupling proof and certificate](../descent/shared_prime_coupling.md).

The five-summand equation remains unresolved. The present coupling gives no triangle constraint when the four prescribed classes have disjoint support.
