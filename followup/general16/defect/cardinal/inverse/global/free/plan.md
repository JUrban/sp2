# Ground states of the smooth problem

Work with the changed diagonal $c=45/128$, masses as well as positions free. Seek the maximum of $2M-\mathcal E/c$ per volume. At scaled stationarity this is exactly mass per volume. The [global minorants](../README.md) give the compactness needed here.

1. Optimize freely in a finite box. Merge close particles and prove a uniform mass bound by sandwiching the equilibrium equations between exponential weights.
2. Take a limit. Local perturbations cannot help, even when they insert new positions. The field is at least $c$ everywhere. Derive the exact response to removing mass and then adding elsewhere. Obtain force, Hessian and pressure conditions.
3. Prove a surface estimate for every finite union of unit grid cubes by swapping two ground states. Use a coarse mesh and transport between neighboring cubes to allocate ordinary volume to each weight.
4. Test realistic competitors and bad formal moments. A real nine-label code, a single class and the whole reciprocal grid at arbitrary scale are immediate first examples. Any formal energy violation by them would indicate that the proposed energy is too strong. A negative result on formal measures of high enough order would instead limit proofs.

The goal remains a sharp bulk bound. Neither the necessary conditions nor finite tests in special families give that conclusion on their own.
