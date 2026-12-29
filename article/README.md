# Scripts de l'article

Generen totes les xifres, les taules de dades i les figures de dades del manuscrit a partir de `data/` i del codi
del model. La figura del flux de treball, la taula S1 i els valors publicats de l'informe de l'INF1-AND
s'introdueixen a mà.

```bash
pip install -r requirements-dev.txt
python article/compara_creixement_franca.py DIR_IFN_FRANCA DIR_IFN   # (opcional) refà article/franca/resultats.json
python article/analisi.py . DIR_IFN                                   # article/generat/ i article/figures/ (~10 min)
```

- `DIR_IFN`: els mateixos fitxers bruts de l'IFN de Lleida que demana `scripts/preparar_ifn.py`. Sense aquest
  argument, `analisi.py` no escriu els recomptes del flux de filtratge (macros `ifnRemesurades…`, `ifnPins…`,
  `ifnTallades…`).
- `DIR_IFN_FRANCA`: carpeta `export_2005_2025` de les dades brutes de l'inventari forestal francès
  (IGN, <https://inventaire-forestier.ign.fr/dataifn/>). L'altitud de les parcel·les franceses es va obtenir de
  l'API d'altimetria de l'IGN i es desa a `franca/altitud_parceles.csv`, perquè no calgui tornar-la a demanar.
- `franca/resultats.json` és el resultat de la comparació amb el calibratge actual; `analisi.py` el llegeix.

`article/generat/` i `article/figures/` no es desen al repositori: es refan amb les ordres de dalt.
