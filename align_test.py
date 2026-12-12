"""
Unit tests provide a way of testing individual components of your program.

This will help you with debugging and making sure you don't break your code!


Here, we provide some unit tests and a skeleton for a few others.
Note that you do not have to follow these exactly, they are designed to help you.


What other unit tests might you want to write?
 - Think about the traceback and writing the output file. 
 - Try to write at least one or two additional tests as you think of them.


To run:
  python align_test.py

Make sure align.py is located in the same directory, and the test_example.input file is present!
"""

import unittest

from align import *
import align

TEST_INPUT_FILE="test_example.input"

class TestAlignmentClasses(unittest.TestCase):

    def test_match_matrix(self):
        """
        Tests match matrix object
        """
        try:
            match_matrix = MatchMatrix()
            match_matrix.set_score("A", "C", 5)
            self.assertEqual(match_matrix.get_score("A", "C"), 5)
            print("Match matrix test passed.")
        except AssertionError as e:
            print(f"Match matrix test FAILED: {e}")
            raise

    def test_score_matrix_score(self):
        """
        Tests score matrix object score set + get methods
        """
        try:
            score_matrix = ScoreMatrix("M", 5, 4)
            score_matrix.set_score(2, 3, 5)
            self.assertEqual(score_matrix.get_score(2, 3), 5)
            print("Score matrix score test passed.")
        except AssertionError as e:
            print(f"Score matrix score test FAILED: {e}")
            raise

    def test_score_matrix_pointers(self):
        """
        Tests score matrix object pointer set + get methods
        """
        try:
            score_matrix = ScoreMatrix("M", 5, 4)
            score_matrix.set_pointers(2, 3, [("Ix", 1, 2), ("M", 2, 2)])
            self.assertEqual(score_matrix.get_pointers(2, 3), [("Ix", 1, 2), ("M", 2, 2)])
            print("Score matrix pointers test passed.")
        except AssertionError as e:
            print(f"Score matrix pointers test FAILED: {e}")
            raise

    def test_param_loading(self):
        """
        Tests AlignmentParameters "load_params_from_file()" function
        """
        align_params = AlignmentParameters()
        align_params.load_params_from_file(TEST_INPUT_FILE)
        self.assertEqual(align_params.seq_a, "AATGC")
        self.assertEqual(align_params.seq_b, "AGGC")
        self.assertTrue(align_params.global_alignment)
        self.assertEqual(align_params.dx, 0.1)
        self.assertEqual(align_params.ex, 0.5)
        self.assertEqual(align_params.dy, 0.6)
        self.assertEqual(align_params.ey, 0.3)
        self.assertEqual(align_params.alphabet_a, "ATGC")
        self.assertEqual(align_params.alphabet_b, "ATGCX")
        self.assertEqual(align_params.len_alphabet_a, 4)
        self.assertEqual(align_params.len_alphabet_b, 5)

        # test that the match match is set up correctly
        # if this fails, make sure you are loading the asymmetric matrix properly!
        match_mat = align_params.match_matrix
        self.assertEqual(match_mat.get_score("A", "X"), 0.3)
        self.assertEqual(match_mat.get_score("C", "G"), -0.3)
        self.assertEqual(match_mat.get_score("G", "C"), 0)
        print("test_param_loading passed.")


    def test_update_ix(self):
        """
        Test AlignmentAlgorithm's update Ix
        """

        try:
            # configure alignment params
            align_params = AlignmentParameters()
            
            align_params.dy = 1
            align_params.ey = 0.5

            # create an alignment object
            align = Align("", "")
            align.align_params = align_params

            align.m_matrix = ScoreMatrix("M", 5, 4)
            align.ix_matrix = ScoreMatrix("Ix", 5, 4)
            align.m_matrix.set_score(2,2, 3)
            align.ix_matrix.set_score(2,2, 2.5)

            # run the method!
            align.update_ix(3, 2)

            score = align.ix_matrix.get_score(3,2)
            self.assertEqual(score, 2)

            self.assertEqual(align.ix_matrix.get_pointers(3,2), {("Ix", 2, 2), ("M", 2, 2)})

            print("test_update_ix passed.")

        except AssertionError as e:
            print(f"test_update_ix FAILED: {e}")
            raise

    def test_update_m(self):
        """
        Test AlignmentAlgorithm's update M
        """
        try:
            align_params = AlignmentParameters()
            align_params.seq_a = "AAT"
            align_params.seq_b = "CAGT"

            align_params.dx = 2
            align_params.ex = 1
            align_params.dy = 2
            align_params.ey = 1

            align_params.match_matrix = MatchMatrix()
            align_params.match_matrix.set_score("A", "A", 3)
            align_params.match_matrix.set_score("A", "C", -2)
            align_params.match_matrix.set_score("A", "G", 0)
            align_params.match_matrix.set_score("A", "T", -1)
            align_params.match_matrix.set_score("T", "T", 3)
            align_params.match_matrix.set_score("T", "G", 1)

            align = Align("", "")
            align.align_params = align_params

            align.m_matrix  = ScoreMatrix("M",  5, 4)
            align.ix_matrix = ScoreMatrix("Ix", 5, 4)
            align.iy_matrix = ScoreMatrix("Iy", 5, 4)

            # These numbers don't have to be right.
            align.m_matrix.set_score(2, 2, 1)
            align.ix_matrix.set_score(2, 2, 1)
            align.iy_matrix.set_score(2, 2, -5)

            align.update_m(3, 3)
            score = align.m_matrix.get_score(3, 3)
            self.assertEqual(score, 2)
            self.assertEqual(align.m_matrix.get_pointers(3, 3), {("M", 2, 2), ("Ix", 2, 2)})

            print("test_update_m passed.")
            return
        except AssertionError as e:
            print(f"test_update_m FAILED: {e}")
            raise

    def test_update_iy(self):
        """
        Test AlignmentAlgorithm's update Iy
        """
        try:
            align_params = AlignmentParameters()
            align_params.seq_a = "AAT"
            align_params.seq_b = "CAGT"

            align_params.dx = 2
            align_params.ex = 1
            align_params.dy = 2
            align_params.ey = 1

            align_params.match_matrix = MatchMatrix()
            align_params.match_matrix.set_score("A", "A", 3)
            align_params.match_matrix.set_score("A", "C", -2)
            align_params.match_matrix.set_score("A", "G", 0)
            align_params.match_matrix.set_score("A", "T", -1)
            align_params.match_matrix.set_score("T", "T", 3)
            align_params.match_matrix.set_score("T", "G", 1)

            align = Align("", "")
            align.align_params = align_params

            align.m_matrix  = ScoreMatrix("M",  5, 4)
            align.ix_matrix = ScoreMatrix("Ix", 5, 4)
            align.iy_matrix = ScoreMatrix("Iy", 5, 4)

            # These numbers don't have to be right.
            align.m_matrix.set_score(2, 2, 5)
            align.iy_matrix.set_score(2, 2, 4)

            align.update_iy(2, 3)
            score = align.iy_matrix.get_score(2, 3)
            self.assertEqual(score, 3)
            self.assertEqual(align.iy_matrix.get_pointers(2, 3), {("Iy", 2, 2), ("M", 2, 2)})

            print("test_update_iy passed.")
            return
        except AssertionError as e:
            print(f"test_update_iy FAILED: {e}")
            raise

    def test_global_traceback_start(self):
        """
        Tests that the global traceback finds the correct start
        """
        try:
            align_params = AlignmentParameters()
            align_params.load_params_from_file(TEST_INPUT_FILE)

            align_params.dx = 3
            align_params.ex = 1
            align_params.dy = 4
            align_params.ey = 1

            align_params.seq_a = "GTTAGCCCCCCCGTTAGC"
            align_params.seq_b = "GTTAGAAAAAAAGTTAGG"

            align = Align("", "")
            align.align_params = align_params
            align.populate_score_matrices()

            print(align.m_matrix.print_scores())
            print(align.ix_matrix.print_scores())
            print(align.iy_matrix.print_scores())

            print(align.m_matrix.print_pointers())
            print(align.ix_matrix.print_pointers())
            print(align.iy_matrix.print_pointers())

            print("GLOBAL TRACEBACK START")
            print(align.find_traceback_start())

            print("test_traceback_start passed.")
            return
        except AssertionError as e:
            print(f"test_traceback_start FAILED: {e}")
            raise

    def test_local_traceback_start(self):
        """
        Tests that the local traceback finds the correct start
        """
        try:
            align_params = AlignmentParameters()
            align_params.load_params_from_file(TEST_INPUT_FILE)

            align_params.global_alignment = False

            align_params.dx = 3
            align_params.ex = 1
            align_params.dy = 4
            align_params.ey = 1

            align_params.seq_a = "GTTAGCCCCCCCGTTAGC"
            align_params.seq_b = "GTTAGAAAAAAAGTTAGG"

            align = Align("", "")
            align.align_params = align_params
            align.populate_score_matrices()

            print(align.m_matrix.print_scores())
            print(align.ix_matrix.print_scores())
            print(align.iy_matrix.print_scores())

            print(align.m_matrix.print_pointers())
            print(align.ix_matrix.print_pointers())
            print(align.iy_matrix.print_pointers())

            print("LOCAL TRACEBACK START")
            print(align.find_traceback_start())

            print("test_local_traceback_start passed.")
            return
        except AssertionError as e:
            print(f"test_local_traceback_start FAILED: {e}")
            raise

    def test_alignment_generation(self):
        """
        Tests that the traceback generates the correct alignment
        Should test local and global alignment!
        """
        try:
            ### FILL IN ###

            print("test_alignment_generation passed.")
            return
        except AssertionError as e:
            print(f"test_alignment_generation FAILED: {e}")
            raise

    def test_output_generation(self):
        """
        Tests that the output file is generated correctly
        Should test local and global alignment!
        """
        try:
            ### FILL IN ###

            print("test_output_generation passed.")
            return
        except AssertionError as e:
            print(f"test_output_generation FAILED: {e}")
            raise


if __name__=='__main__':
    unittest.main()