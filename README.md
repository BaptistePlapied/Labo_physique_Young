# Labo de physique : Fentes de Young

## Contenu

| Fichier        | Description                                                                                  |
| -------------- | -------------------------------------------------------------------------------------------- |
| `calcul.ipynb` | Notebook complet : données, calculs, histogramme d'incertitude et graphes (sorties incluses) |
| `calcul.py`    | Même code en script Python                                                                   |

## Méthode

La longueur d'onde est calculée avec :

$$\lambda = \frac{a}{m}\frac{x}{L}$$

où $a$ est l'interfente, $x$ la position de la frange de mode $m$ et $L$ la distance fentes-écran.

Les incertitudes sont combinées en quadrature :

$$u_C = \sqrt{u_A^2 + u_B^2}, \qquad U_C = k u_C \quad (k = 2)$$

avec $u_A$ l'incertitude de répétabilité et $u_B$ les contributions de $a$, de la lecture de $x$ et de $L$.

## Utilisation

```bash
pip install numpy matplotlib
python calcul.py
```

Ou ouvrir `calcul.ipynb` dans Jupyter / VS Code (les résultats sont déjà affichés, il n'est pas nécessaire de relancer le code).

## Résultats

Les graphes produits :

- Contributions de chaque source à l'incertitude (en nm)
- Part de chaque source dans la variance (en %)
- Longueurs d'onde mesurées avec leurs incertitudes élargies
- Franges de Young dans la tache de diffraction

## Auteur

Baptiste Plapied
