"""The closed list of codes, the hash of the rules and the tables that decide what is drawn."""
import hashlib
import os
import re
import unittest

import distance_figure as df
from distance_figure import report, rules

from . import helpers

PACKAGE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'distance_figure')


def source_text():
    out = ''
    for name in sorted(os.listdir(PACKAGE)):
        if name.endswith('.py'):
            with open(os.path.join(PACKAGE, name)) as f:
                out += f.read()
    return out


ROOT = os.path.dirname(PACKAGE)


def text_files(extensions=('.py', '.md', '.toml', '.yml', '.txt', '.svg')):
    """The text files that the repository holds, with no fixtures, no caches and no build output."""
    skip = ('.git', '__pycache__', 'fixtures', 'reference', 'build', 'dist')
    for folder, dirs, files in os.walk(ROOT):
        dirs[:] = [d for d in dirs if d not in skip and not d.endswith('.egg-info')]
        for name in sorted(files):
            if name.endswith(extensions) or name in ('LICENSE', '.gitignore'):
                yield os.path.join(folder, name)


class Codes(unittest.TestCase):
    def test_every_code_in_the_source_is_in_the_list(self):
        used = set(re.findall(r"Refusal\('([a-z-]+)'", source_text()))
        self.assertTrue(used)
        self.assertLessEqual(used, set(rules.CODES))

    def test_every_code_of_the_list_is_used_in_the_source(self):
        used = set(re.findall(r"Refusal\('([a-z-]+)'", source_text()))
        self.assertEqual(used, set(rules.CODES))

    def test_every_code_has_a_hostile_file(self):
        got = {e['code'] for e in helpers.expected().values() if e['mode'] != 'support'}
        self.assertEqual(got, set(rules.CODES))

    def test_messages_are_sentences(self):
        for code, text in rules.CODES.items():
            self.assertRegex(code, r'^[a-z]+(-[a-z]+)*$')
            self.assertTrue(text.endswith('.') and text[0].isupper(), code)

    def test_codes_are_not_changed_by_a_run(self):
        before = dict(rules.CODES)
        df.make(helpers.pocket_cif().encode(), **helpers.options())
        self.assertEqual(before, rules.CODES)


class Hash(unittest.TestCase):
    def test_the_hash_is_the_hash_of_the_description(self):
        self.assertEqual(report.rules_sha256(), hashlib.sha256(report.canonical(report.rules_description())).hexdigest())

    def test_every_constant_is_in_the_description(self):
        text = report.canonical(report.rules_description()).decode('ascii')
        names = [n for n in dir(rules) if n.isupper() and n not in ('VERSION', 'TOOL')]
        self.assertGreaterEqual(len(names), 14)
        description = report.rules_description()
        wanted = {'QUANTITY': 'quantity', 'DEFAULTS': 'defaults', 'LIMITS': 'limits', 'CANVAS': 'canvas', 'VIEW': 'view',
                  'STICK': 'stick', 'SVG_DECIMALS': 'svg_decimals', 'ELEMENTS': 'elements', 'HYDROGEN': 'hydrogen',
                  'PALETTE': 'palette', 'FONT': 'font', 'MONO': 'mono', 'ALTLOCS': 'altlocs', 'SOURCES': 'sources',
                  'THEMES': 'themes', 'CODES': 'codes', 'NOT_DONE': 'not_done', 'NOISE': 'noise'}
        for name in names:
            self.assertIn(name, wanted, name)
            self.assertIn(wanted[name], description)
        self.assertTrue(text)

    def test_a_changed_constant_changes_the_hash(self):
        before = report.rules_sha256()
        for table, key in ((rules.CANVAS, 'width'), (rules.VIEW, 'tie'), (rules.STICK, 'tolerance'), (rules.LIMITS, 'max_measures')):
            old = table[key]
            table[key] = old + 1
            try:
                self.assertNotEqual(report.rules_sha256(), before, key)
            finally:
                table[key] = old
        old = rules.PALETTE['light']['measure']
        rules.PALETTE['light']['measure'] = '#000000'
        try:
            self.assertNotEqual(report.rules_sha256(), before)
        finally:
            rules.PALETTE['light']['measure'] = old
        self.assertEqual(report.rules_sha256(), before)

    def test_the_hash_is_a_sha256(self):
        self.assertRegex(report.rules_sha256(), r'^[0-9a-f]{64}$')

    def test_the_description_is_plain_data(self):
        import json
        json.dumps(report.rules_description())


class Tables(unittest.TestCase):
    def test_every_element_has_a_radius_and_two_colours(self):
        for element, row in rules.ELEMENTS.items():
            self.assertEqual(element, element.upper())
            self.assertGreater(row[0], 0.2)
            self.assertLess(row[0], 2.5)
            self.assertRegex(row[1], r'^#[0-9a-f]{6}$')
            self.assertRegex(row[2], r'^#[0-9a-f]{6}$')
            self.assertNotEqual(row[1], row[2])

    def test_the_hydrogens_have_a_radius(self):
        for h in rules.HYDROGEN:
            self.assertIn(h, rules.ELEMENTS)

    def test_the_palettes_have_the_same_keys(self):
        self.assertEqual(set(rules.PALETTE), set(rules.THEMES))
        keys = [set(p) for p in rules.PALETTE.values()]
        self.assertEqual(keys[0], keys[1])
        for p in rules.PALETTE.values():
            for v in p.values():
                self.assertRegex(v, r'^#[0-9a-f]{6}$')

    def test_limits_are_whole_positive_numbers(self):
        for k, v in rules.LIMITS.items():
            self.assertIsInstance(v, int, k)
            self.assertGreater(v, 0, k)

    def test_the_defaults_are_accepted_by_the_options(self):
        from distance_figure import api
        defaults = dict(rules.DEFAULTS)
        defaults['measure'] = [['C:601:HEM:FE', 'D:602:LIG:N1']]
        api.normalize(**defaults)
        self.assertEqual(set(defaults) - {'measure'}, set(rules.DEFAULTS))

    def test_the_not_done_list_has_a_reason_for_each_item(self):
        ids = [n['id'] for n in rules.NOT_DONE]
        self.assertEqual(len(ids), len(set(ids)))
        for n in rules.NOT_DONE:
            self.assertEqual(set(n), {'id', 'reason'})
            self.assertGreater(len(n['reason']), 20)

    def test_the_noise_numbers_are_positive(self):
        self.assertEqual(set(rules.NOISE['view_px']), {'least_spread', 'plane', 'axis'})
        for v in rules.NOISE['view_px'].values():
            self.assertGreater(v, 0)

    def test_the_version_is_one_dot_zero_dot_zero(self):
        self.assertEqual(rules.VERSION, '1.0.0')
        self.assertEqual(df.VERSION, rules.VERSION)
        self.assertEqual(df.__version__, rules.VERSION)

    def test_the_canvas_is_wide_enough_for_the_wrapped_text(self):
        c = rules.CANVAS
        # a monospace character is about 0.62 of the font size wide
        self.assertLess(c['wrap'] * 0.62 * c['font_size'] + c['margin'] / 2.0, c['width'])


class TheText(unittest.TestCase):
    def test_no_long_dashes_in_the_text_of_the_repository(self):
        for path in text_files():
            with open(path, encoding='utf-8') as f:
                text = f.read()
            self.assertFalse('\u2014' in text or '\u2013' in text, os.path.basename(path))

    def test_no_tool_names_and_no_group_words(self):
        # the names are put together here so that this file does not hold them
        names = ['cla' + 'ude', 'anthro' + 'pic', 'op' + 'enai', 'copi' + 'lot', 'chat' + 'gpt', 'son' + 'net', 'op' + 'us ', 'gem' + 'ini', 'co-auth' + 'ored']
        for path in text_files():
            with open(path, encoding='utf-8') as f:
                text = f.read().lower()
            for name in names:
                self.assertFalse(name in text, '%s holds %r' % (os.path.basename(path), name))
            if path.endswith('.md') or path.endswith('.py') and os.sep + 'distance_figure' + os.sep in path:
                for word in (r'\bwe\b', r'\bour\b', r'\byou\b', r'\byour\b'):
                    self.assertIsNone(re.search(word, text), '%s holds %s' % (os.path.basename(path), word))

    def test_no_local_path_and_no_address_in_the_text(self):
        for path in list(text_files()) + [helpers.ENTRY]:
            with open(path, encoding='utf-8') as f:
                text = f.read()
            for bad in ('/Us' + 'ers/', '/Vol' + 'umes/', '/ho' + 'me/'):
                self.assertFalse(bad in text, '%s holds %s' % (os.path.basename(path), bad))
            self.assertIsNone(re.search(r'[A-Za-z0-9._-]+@[A-Za-z0-9-]+\.[A-Za-z]{2,}', text), os.path.basename(path))

    def test_the_licence_is_mit_and_names_the_author(self):
        with open(os.path.join(ROOT, 'LICENSE'), encoding='utf-8') as f:
            text = f.read()
        self.assertIn('MIT License', text)
        self.assertIn('Muhammad Talaat', text)

    def test_the_version_is_one_everywhere(self):
        with open(os.path.join(ROOT, 'pyproject.toml'), encoding='utf-8') as f:
            self.assertIn('version = "%s"' % rules.VERSION, f.read())
        self.assertEqual(rules.VERSION, '1.0.0')


if __name__ == '__main__':
    unittest.main()
