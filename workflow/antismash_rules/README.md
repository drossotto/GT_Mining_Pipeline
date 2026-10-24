# Custom antiSMASH detection rules

One rule per family, each appended to `cluster_rules/loose.txt` of antiSMASH 8.0 and
built into that family's own container image (Figure S1). Rules are kept separate
because combining them in one image would change what each run detects.

CUTOFF and NEIGHBOURHOOD are in kilobases. CONDITIONS name the HMM profiles that
trigger the rule. Any profile that is not part of stock antiSMASH 8.0 must ship with
the image definition.