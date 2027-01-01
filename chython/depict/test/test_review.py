# -*- coding: utf-8 -*-
#
#  Copyright 2026, 2027 Ramil Nugmanov <nougmanoff@protonmail.com>
#  This file is part of chython.
#
#  chython is free software; you can redistribute it and/or modify
#  it under the terms of the GNU Lesser General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
#  GNU Lesser General Public License for more details.
#
#  You should have received a copy of the GNU Lesser General Public License
#  along with this program; if not, see <https://www.gnu.org/licenses/>.
#
import json
import sys
import threading
from urllib.error import HTTPError
from urllib.request import Request, urlopen

from pytest import mark, raises

from scripts.depict.approved import read_library
from scripts.depict.review import Renderer, Review, read_review, render, serve, write_review
from scripts.depict.scoring import layout_fn, score_row


# the review page's HTTP server: a dev tool whose sockets close early on Windows (WinError 10038)
served = mark.skipif(sys.platform == 'win32', reason='the review server is not supported on Windows')


def test_a_comment_survives_tabs_newlines_and_backslashes(tmp_path):
    rows = {'a': {'id': 'a', 'verdict': 'like', 'comment': 'x\ty\nz \\t', 'commit': 'abc', 'hash': 'h',
                  'time': 't', 'engine': 'greedy'}}
    write_review(tmp_path / 'r.tsv', rows)
    assert read_review(tmp_path / 'r.tsv') == rows


def test_render_draws_both_sides_of_a_reaction_and_hashes_the_plane():
    out = render({'id': 'r', 'stratum': 'rxn', 'smiles': 'CCO.CC(=O)O>>CCOC(C)=O'})
    assert out['ok'] and len(out['svg']) == len(out['num']) == 3
    again = render({'id': 'r', 'smiles': 'CCO.CC(=O)O>>CCOC(C)=O', 'plane': out['plane']})
    assert again['hash'] == out['hash']


@served
def test_likes_dislikes_and_comments_are_stored(tmp_path):
    corpus = tmp_path / 'corpus.tsv'
    corpus.write_text('id\tstratum\tsmiles\nhard:phenol\thard\tOc1ccccc1\nrxn:1\trxn\tCC>>CC\n')
    app = Review(corpus, tmp_path / 'review.tsv')
    server = serve(app, 0, prefill=False)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    url = f'http://127.0.0.1:{server.server_address[1]}'

    def post(body):
        return json.load(urlopen(Request(f'{url}/vote', data=json.dumps(body).encode(), method='POST')))
    try:
        drawn = json.load(urlopen(f'{url}/draw?id=hard:phenol'))
        assert drawn['ok'] and drawn['metrics']['ovl61'] == 0 and '<svg' in drawn['svg'][0]
        with raises(HTTPError) as conflict:
            post({'id': 'hard:phenol', 'verdict': 'like', 'hash': 'stale'})
        assert conflict.value.code == 409
        assert not app.review and not read_library(app.approved_path)
        vote = post({'id': 'hard:phenol', 'verdict': 'like', 'comment': 'fine', 'hash': drawn['hash']})
        assert vote['hash'] == drawn['hash']
        assert post({'id': 'rxn:1', 'verdict': 'like'})['verdict'] == 'like'
        assert read_review(tmp_path / 'review.tsv')['hard:phenol']['comment'] == 'fine'
        listed = {r['id']: r for r in json.load(urlopen(f'{url}/list'))['rows']}
        assert listed['hard:phenol']['verdict'] == 'like' and not listed['hard:phenol']['changed']
        post({'id': 'hard:phenol', 'verdict': 'dislike'})
        assert read_review(tmp_path / 'review.tsv')['hard:phenol']['verdict'] == 'dislike'
    finally:
        server.shutdown()
        server.server_close()
        app.render.close()


def test_an_old_review_file_reads_as_the_chython_engine_and_keeps_every_field(tmp_path):
    path = tmp_path / 'review.tsv'
    path.write_text('id\tverdict\tcomment\tcommit\thash\ttime\nhard:a\tlike\tok\tabc\t123\tT1\n')
    review = read_review(path)
    assert review['hard:a']['engine'] == 'chython'
    write_review(path, review)
    again = read_review(path)
    assert again == review and again['hard:a']['comment'] == 'ok' and again['hard:a']['hash'] == '123'


@served
def test_a_vote_records_the_engine(tmp_path):
    corpus = tmp_path / 'corpus.tsv'
    corpus.write_text('id\tstratum\tsmiles\nhard:phenol\thard\tOc1ccccc1\n')
    app = Review(corpus, tmp_path / 'review.tsv', engine='greedy')
    try:
        v = app.vote('hard:phenol', 'dislike')
        assert v['engine'] == 'greedy' and read_review(tmp_path / 'review.tsv')['hard:phenol']['engine'] == 'greedy'
    finally:
        app.render.close()


@served
@mark.parametrize('engine, suffix', [('chython', ''), ('greedy', ':greedy')])
def test_a_baseline_draws_its_saved_plane(tmp_path, engine, suffix):
    corpus = tmp_path / 'corpus.tsv'
    corpus.write_text('id\tstratum\tsmiles\nhard:phenol\thard\tOc1ccccc1\n')
    run = tmp_path / 'run'
    run.mkdir()
    rec = score_row({'id': 'hard:phenol', 'stratum': 'hard', 'smiles': 'Oc1ccccc1'}, layout_fn(engine))
    (run / f'{engine}.jsonl').write_text(json.dumps(rec) + '\n')
    app = Review(corpus, tmp_path / 'review.tsv', baseline=f'{run}{suffix}')
    try:
        drawn = app.draw('hard:phenol', base=True)
        assert drawn['ok'] and drawn['plane'] == rec['plane']
    finally:
        app.render.close()


@served
def test_a_vote_on_a_drawn_row_does_not_wait_for_the_renderer(tmp_path):
    corpus = tmp_path / 'corpus.tsv'
    corpus.write_text('id\tstratum\tsmiles\nhard:phenol\thard\tOc1ccccc1\n')
    app = Review(corpus, tmp_path / 'review.tsv')
    try:
        drawn = app.draw('hard:phenol')
        app.render.lock.acquire()                       # the renderer busy, as prefill keeps it
        try:
            out = []
            t = threading.Thread(target=lambda: out.append(app.vote('hard:phenol', 'like')))
            t.start()
            t.join(5)
            assert out and out[0]['hash'] == drawn['hash']
        finally:
            app.render.lock.release()
    finally:
        app.render.close()


@served
def test_a_drawn_row_is_served_while_the_renderer_is_busy(tmp_path):
    corpus = tmp_path / 'corpus.tsv'
    corpus.write_text('id\tstratum\tsmiles\nhard:phenol\thard\tOc1ccccc1\n')
    app = Review(corpus, tmp_path / 'review.tsv')
    try:
        drawn = app.draw('hard:phenol')
        app.render.lock.acquire()                       # the renderer busy, as prefill keeps it
        try:
            out = []
            t = threading.Thread(target=lambda: out.append(app.draw('hard:phenol')))
            t.start()
            t.join(5)
            assert out and out[0]['hash'] == drawn['hash']
        finally:
            app.render.lock.release()
    finally:
        app.render.close()


def test_a_worker_killed_on_a_stall_keeps_every_drawing_done():
    r = Renderer()
    try:
        r.fresh()
        r.cache[('hard:a', False)] = {'id': 'hard:a', 'ok': True}
        r.close()                                       # as a stalled row kills the worker
        r.fresh()
        assert r.proc is not None and r.cache == {('hard:a', False): {'id': 'hard:a', 'ok': True}}
    finally:
        r.close()


@served
def test_a_like_approves_the_drawing_and_a_dislike_withdraws_it(tmp_path):
    corpus = tmp_path / 'corpus.tsv'
    corpus.write_text('id\tstratum\tsmiles\nhard:phenol\thard\tOc1ccccc1\n')
    app = Review(corpus, tmp_path / 'review.tsv')
    try:
        drawn = app.draw('hard:phenol')
        assert not drawn['approved']
        app.vote('hard:phenol', 'like')
        assert app.listing()['rows'][0]['approved']
        assert app.draw('hard:phenol')['approved']
        assert read_library(tmp_path / 'approved.tsv') == {'hard:phenol': ('Oc1ccccc1', [[round(v, 6) for v in p]
                                                                                       for p in drawn['plane'][0]])}
        app.vote('hard:phenol', 'dislike')
        assert not app.listing()['rows'][0]['approved']
        assert read_library(tmp_path / 'approved.tsv') == {}
    finally:
        app.render.close()


@served
def test_one_participant_reaction_cannot_enter_the_molecule_library(tmp_path):
    corpus = tmp_path / 'corpus.tsv'
    corpus.write_text('id\tstratum\tsmiles\nr\trxn\tCC>>\nm\tmol\tCC\n')
    library = tmp_path / 'approved.tsv'
    library.write_text('id\tsmiles\tplane\nold\tCC>>\t[[0,0],[1,0]]\n')
    app = Review(corpus, tmp_path / 'review.tsv')
    try:
        assert app.vote('r', 'like')['verdict'] == 'like'
        assert 'r' not in read_library(library)
        assert not app.draw('m')['approved']
    finally:
        app.render.close()


@mark.parametrize('plane', [[[[0, 0]]], [[[0, 0]], [[0, 0], [1, 1]]]])
def test_review_rejects_baseline_with_wrong_participant_or_atom_count(plane):
    result = render({'id': 'r', 'smiles': 'C>>O', 'plane': plane})
    assert not result['ok'] and 'counts' in result['error']
