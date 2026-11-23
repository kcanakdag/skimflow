import io
import os
import subprocess
import sys
import tarfile
import tempfile
import unittest

BIN = os.path.join(os.path.dirname(__file__), '..', 'bin')
SCRIPT = os.path.join(BIN, 'usco_genes.py')
SC = 'busco_sequences/single_copy_busco_sequences/'


def _run(*args):
    return subprocess.run([sys.executable, SCRIPT] + list(args),
                          capture_output=True, text=True, check=True)


def _read_fasta(path):
    out, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith('>'):
                name = line[1:]
                out[name] = ''
            elif name:
                out[name] += line
    return out


def _packed_busco(root, files):
    """BUSCO dir whose sequences are packed into details.tar.gz."""
    run = os.path.join(root, 'run_metazoa_odb10')
    os.makedirs(run)
    with tarfile.open(os.path.join(run, 'details.tar.gz'), 'w:gz') as tar:
        for name, text in files.items():
            data = text.encode()
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    return root


class TestHarvest(unittest.TestCase):
    def test_packed_single_copy_only(self):
        d = tempfile.mkdtemp()
        busco = _packed_busco(os.path.join(d, 'S1_busco'), {
            SC + '100at1.faa': '>c1:1-90\nMKV\nLL*\n',
            SC + '200at1.faa': '>c2:5-50\nMAA\n',
            SC + '200at1.gff': 'ignored\n',
            SC + '300at1.faa': '>a\nMK\n>b\nMR\n',           # two copies: skipped
            'busco_sequences/fragmented_busco_sequences/400at1.faa': '>f\nMQ\n',
        })
        out = os.path.join(d, 'S1.usco.faa')
        _run('harvest', '--busco-dir', busco, '--sample-id', 'S1',
             '--label', 'Syllis okadai', '--out', out)
        recs = _read_fasta(out)
        self.assertEqual(recs, {'100at1|Syllis_okadai': 'MKVLL',
                                '200at1|Syllis_okadai': 'MAA'})

    def test_plain_folder(self):
        d = tempfile.mkdtemp()
        sc = os.path.join(d, 'S2_busco', 'run_metazoa_odb10', SC)
        os.makedirs(sc)
        with open(os.path.join(sc, '100at1.faa'), 'w') as fh:
            fh.write('>x\nmkv\n')
        out = os.path.join(d, 'S2.usco.faa')
        _run('harvest', '--busco-dir', os.path.join(d, 'S2_busco'),
             '--sample-id', 'S2', '--out', out)
        self.assertEqual(_read_fasta(out), {'100at1|S2': 'MKV'})


class TestAggregate(unittest.TestCase):
    def _sample(self, d, sid, label, genes):
        with open(os.path.join(d, sid + '.usco.faa'), 'w') as fh:
            for g in genes:
                fh.write('>%s|%s\nM%s\n' % (g, label, g))

    def test_filters(self):
        d = tempfile.mkdtemp()
        ind = os.path.join(d, 'in')
        os.makedirs(ind)
        all_genes = ['g%d' % i for i in range(10)]
        self._sample(ind, 'A', 'Sp_a', all_genes)
        self._sample(ind, 'B', 'Sp_b', all_genes[:8])
        self._sample(ind, 'C', 'Sp_c', all_genes[:6])
        self._sample(ind, 'D', 'Sp_d', all_genes[:5])
        self._sample(ind, 'E', 'Sp_e', ['g0'])                   # too few genes
        out = os.path.join(d, 'out')
        _run('aggregate', '--in-dir', ind, '--outdir', out,
             '--min-genes', '3', '--min-occupancy', '0.75', '--min-taxa', '2')
        # 4 samples kept, a gene needs >= 3 of them: g0..g5
        files = sorted(os.listdir(os.path.join(out, 'usco')))
        self.assertEqual(files, ['BUSCO_g%d.faa' % i for i in range(6)])
        g5 = _read_fasta(os.path.join(out, 'usco', 'BUSCO_g5.faa'))
        self.assertEqual(sorted(g5), ['Sp_a', 'Sp_b', 'Sp_c'])
        self.assertNotIn('Sp_e', _read_fasta(os.path.join(out, 'usco', 'BUSCO_g0.faa')))
        with open(os.path.join(out, 'usco_occupancy.tsv')) as fh:
            rows = [l.rstrip('\n').split('\t') for l in fh][1:]
        self.assertIn(['E', 'Sp_e', '1', 'no', '0'], rows)
        self.assertIn(['D', 'Sp_d', '5', 'yes', '5'], rows)

    def test_duplicate_labels_get_sample_id_suffix(self):
        d = tempfile.mkdtemp()
        ind = os.path.join(d, 'in')
        os.makedirs(ind)
        for sid in ('X1', 'X2', 'Y', 'Z'):
            self._sample(ind, sid, 'Same' if sid.startswith('X') else sid, ['g1'])
        out = os.path.join(d, 'out')
        _run('aggregate', '--in-dir', ind, '--outdir', out, '--min-genes', '1')
        recs = _read_fasta(os.path.join(out, 'usco', 'BUSCO_g1.faa'))
        self.assertEqual(sorted(recs), ['Same__X1', 'Same__X2', 'Y', 'Z'])

    def test_dropped_duplicate_does_not_rename_partner(self):
        d = tempfile.mkdtemp()
        ind = os.path.join(d, 'in')
        os.makedirs(ind)
        genes = ['g1', 'g2']
        self._sample(ind, 'X1', 'Same', genes)
        self._sample(ind, 'X2', 'Same', ['g1'])                  # dropped
        for sid in ('Y', 'Z', 'W'):
            self._sample(ind, sid, sid, genes)
        out = os.path.join(d, 'out')
        _run('aggregate', '--in-dir', ind, '--outdir', out, '--min-genes', '2')
        recs = _read_fasta(os.path.join(out, 'usco', 'BUSCO_g1.faa'))
        self.assertEqual(sorted(recs), ['Same', 'W', 'Y', 'Z'])

    def test_occupancy_has_no_float_rounding(self):
        d = tempfile.mkdtemp()
        ind = os.path.join(d, 'in')
        os.makedirs(ind)
        # 100 samples, g1 in exactly 55: kept with --min-occupancy 0.55
        for i in range(100):
            self._sample(ind, 'S%03d' % i, 'S%03d' % i, ['g0'] + (['g1'] if i < 55 else []))
        out = os.path.join(d, 'out')
        _run('aggregate', '--in-dir', ind, '--outdir', out, '--min-genes', '1',
             '--min-occupancy', '0.55')
        self.assertIn('BUSCO_g1.faa', os.listdir(os.path.join(out, 'usco')))

    def test_sample_without_kept_genes_is_not_in_tree(self):
        d = tempfile.mkdtemp()
        ind = os.path.join(d, 'in')
        os.makedirs(ind)
        for sid in ('A', 'B', 'C', 'D'):
            self._sample(ind, sid, sid, ['g1', 'g2'])
        self._sample(ind, 'E', 'E', ['h1', 'h2'])                # shares no gene
        out = os.path.join(d, 'out')
        _run('aggregate', '--in-dir', ind, '--outdir', out, '--min-genes', '2')
        with open(os.path.join(out, 'usco_occupancy.tsv')) as fh:
            rows = [l.rstrip('\n').split('\t') for l in fh][1:]
        self.assertIn(['E', 'E', '2', 'no', '0'], rows)
        self.assertIn(['A', 'A', '2', 'yes', '2'], rows)

    def test_too_few_samples_gives_no_genes(self):
        d = tempfile.mkdtemp()
        ind = os.path.join(d, 'in')
        os.makedirs(ind)
        self._sample(ind, 'A', 'A', ['g1'])
        out = os.path.join(d, 'out')
        _run('aggregate', '--in-dir', ind, '--outdir', out, '--min-genes', '1')
        self.assertEqual(os.listdir(os.path.join(out, 'usco')), [])


if __name__ == '__main__':
    unittest.main()
