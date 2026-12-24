"""The hash of the rules and the bytes of a sidecar. A sidecar holds no date, no machine and no path. MIT licence."""
import hashlib
import json

from . import rules


def canonical(obj):
    """The object as bytes that are the same for the same content: sorted keys, no spaces, ASCII."""
    return json.dumps(obj, sort_keys=True, separators=(',', ':'), ensure_ascii=True).encode('ascii')


def rules_description():
    """Everything that decides what is drawn or printed apart from the input and the options."""
    return {
        'quantity': rules.QUANTITY, 'defaults': rules.DEFAULTS, 'limits': rules.LIMITS, 'canvas': rules.CANVAS,
        'view': rules.VIEW, 'stick': rules.STICK, 'svg_decimals': rules.SVG_DECIMALS,
        'elements': {k: list(v) for k, v in rules.ELEMENTS.items()}, 'hydrogen': list(rules.HYDROGEN),
        'palette': rules.PALETTE, 'font': rules.FONT, 'mono': rules.MONO, 'altlocs': list(rules.ALTLOCS),
        'sources': list(rules.SOURCES), 'themes': list(rules.THEMES), 'codes': rules.CODES, 'not_done': rules.NOT_DONE,
        'noise': rules.NOISE,
    }


def rules_sha256():
    return hashlib.sha256(canonical(rules_description())).hexdigest()
