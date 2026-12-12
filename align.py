
"""

This file provides skeleton code for align.py. 

Locations with "FILL IN" in comments are where you need to add code.

Note - you MUST follow this structure or else the autograder will not run properly

Usage: python align.py input_file output_file

"""

import sys

#### ------ USEFUL FUNCTIONS ------- ####
def fuzzy_equals(a, b):
    """
    Checks if two floating point numbers a, b are equivalent.
    """
    epsilon = 10**(-6) 
    return (abs(a - b) < epsilon)
    

#### ------- CLASSES ------- ####

class MatchMatrix(object):
    """
    Match matrix class stores the scores of matches in a data structure.

    === Attributes ===
    scores: a dictionary with keys (a,b) whose value is the the score of 
    matching a in sequence A to b in sequence B.
    """
    def __init__(self):
        self.scores = {}

    def set_score(self, a, b, score):
        """
        Updates or adds a score for a specified match.

        Inputs:
           a = the character from sequence A
           b = the character from sequence B
           score = the score to be set
        """
        self.scores[(a, b)] = score

    def get_score(self, a, b):
        """
        Returns the score for a particular match, where a is the
        character from sequence A and b is from sequence A.

        Inputs:
           a = the character from sequence A
           b = the character from sequence B
        Returns:
           the score of that match
        """
        return self.scores[(a, b)]


class ScoreEntry(object):
    """
    A ScoreEntry object represents a cell in a ScoreMatrix. It holds 
    the score at that cell along with the pointers to the predecessor 
    cell(s) used in the traceback procedure.

    === Attributes ===
    score: the score of that entry.
    pointers: the set of pointers tracking how that score was obtained.
    """

    def __init__(self, score=0.0):
        self.score = score
        self.pointers = set() # A set of pointers to predecessors of the form (matrix_name, row, col).

class ScoreMatrix(object):
    """
    Object to store a score matrix, which generated during the alignment process. 
    The score matrix consists of a 2-D array of ScoreEntries that are updated during 
    alignment and used to output the maximum alignment.

    === Attributes ===
    name: the name/identifier for the score matrix - Ix, Iy, or M.
    nrow: the number of rows for the matrix
    ncol: the number of columns for the matrix
    score_matrix: the actual object storing the ScoreEntry objects.
    """

    def __init__(self, name, nrow, ncol):
        self.name = name
        self.nrow = nrow
        self.ncol = ncol
        self.score_matrix = [[ScoreEntry() for i in range(ncol)] for j in range(nrow)]

    def get_score(self, row, col) -> float:
        """
        Inputs:
            row = the row index in which we seek the score
            col = the column index in which we seek the score

        Output:
        The score in row, col of the matrix.
        """
    
        return self.score_matrix[row][col].score
    
    def set_score(self, row, col, score) -> None: 
        """
        Sets a score in the score matrix.

        Inputs:
            row = the row index in which we will set the score
            col = the column index in which we will set the score
            score = the score to be set
        """

        self.score_matrix[row][col].score = score
        return
        
    def get_pointers(self, row, col):
        """
        Returns the indices of the entries that are pointed to
        This should be formatted as a list of tuples:
         ex. [(1,1), (1,0)]

        Inputs:
            row = the row index in which we seek the score
            col = the column index in which we seek the score
        """

        return self.score_matrix[row][col].pointers

    def set_pointers(self, row, col, pointers):
        """
        Set the pointers in row, col of the score matrix (self). 

        Inputs:
            row = the row in which the pointers will be set
            col = the column in which the pointers will be set
            pointers = a set of tuples of the form (matrix_name, point_row, point_col), 
            where matrix_name specifies the name of the matrix to be pointed to 
            (M, Ix or Iy). point_row and point_col specify which element is to be
            pointed to.
        """

        self.score_matrix[row][col].pointers = pointers
        return

    def print_scores(self):
        """
        Returns a nicely formatted string containing the scores in the score matrix. Use this for debugging!

        Example:
        M=
            0.0, 0.0, 0.0, 0.0, 0.0
            0.0, 1.0, 0.0, 0.0, 0.0
            0.0, 1.0, 1.0, 1.0, 1.0
            0.0, 0.0, 1.0, 1.0, 1.0
            0.0, 0.0, 2.0, 2.0, 1.0
            0.0, 0.0, 1.0, 2.0, 3.0

        """

        score_lists = []

        for row in range(self.nrow):
            row_scores = []
            for col in range(self.ncol):
                row_scores.append(self.get_score(row, col))
            score_lists.append(row_scores)
        
        score_string = f'Score matrix of {self.name}: \n \n'
        for score_list in score_lists:
            for score in score_list:
                score_string += str(score) + ' '
            score_string += '\n'

        return score_string

    def print_pointers(self):
        """
        Returns a nicely formatted string containing the pointers for each entry 
        in the score matrix. Use this for debugging!
        """

        lines = [f"Pointers for {self.name}:"]

        for row in range(self.nrow):
            row_strs = []
            # I used Claude to help me format the strings for the pointers.
            for col in range(self.ncol):
                pointers = self.get_pointers(row, col)
                ptr_str = ", ".join(f"{name}({r},{c})" for (name, r, c) in sorted(pointers))
                row_strs.append(f"({row},{col}):{{{ptr_str}}}")
            lines.append("  ".join(row_strs))

        return "\n".join(lines)

class AlignmentParameters(object):
    """
    Object to hold a set of alignment parameters from an input file.

    === Attributes ===
    seq_a: sequence A
    seq_b: sequence B
    global_alignment: indicates whether global or local alignment has been chosen by the user
    dx: gap open penalty in A
    ex: gap extension penalty in A
    dy: gap open penalty in B
    ey: gap extension penalty in B
    alphabet_a: all the possible letters in sequence A
    alphabet_b: all the possible letters in sequence B
    match_matrix: the match matrix
    """

    def __init__(self):
        # default values for variables that are filled in by reading
        # the input alignment file
        self.seq_a = ""
        self.seq_b = ""

        self.global_alignment = False 

        self.dx = 0
        self.ex = 0
        self.dy = 0
        self.ey = 0

        self.alphabet_a = "" 
        self.alphabet_b = ""
        self.len_alphabet_a = 0
        self.len_alphabet_b = 0

        self.match_matrix = MatchMatrix()

    def load_params_from_file(self, input_file): 
        """
        Reads the parameters from an input file and stores in the object

        Input:
           input_file = specially formatted alignment input file
        """
        with open(input_file) as in_file:
            lines = [line.strip() for line in in_file if line.strip()]
        
        self.seq_a = lines[0]
        self.seq_b = lines[1]

        self.global_alignment = not bool(int(lines[2])) # Convert the string to a boolean.

        # Define the penalty parameters.
        penalty_params = lines[3].split()
        self.dx = float(penalty_params[0])
        self.ex = float(penalty_params[1])
        self.dy = float(penalty_params[2])
        self.ey = float(penalty_params[3])

        self.len_alphabet_a = int(lines[4])
        self.alphabet_a = lines[5]
        self.len_alphabet_b = int(lines[6])
        self.alphabet_b = lines[7]

        # Set up the match matrix.
        for line in lines[8:]:
            line_list = line.split()
            a = line_list[2]
            b = line_list[3]
            score = line_list[4]
            self.match_matrix.set_score(a, b, float(score))
            
class Align(object):
    """
    Object to hold and run an alignment; running is accomplished by using "align()".

    === Attributes ===
    align_params: the AlignmentParameters object
    m_matrix: the score matrix M
    ix_matrix: the score matrix I_x
    iy_matrix: the score matrix I_y
    """

    def __init__(self, input_file, output_file):
        """
        Input:
            input_file = file with the input for running an alignment
            output_file = file to write the output alignments to
        """
        self.input_file = input_file
        self.output_file = output_file
        self.align_params = AlignmentParameters() 

        # Note the below three lines is ensure the autograder runs properly.
        # You should leave the below three lines as is but then
        # Initialize m_matrix, ix_matrix, and iy_matrix in populate_score_matrices
        self.m_matrix = None
        self.ix_matrix = None
        self.iy_matrix = None

    def align(self):
        """
        The main method for running alignment.

        Load the parameters, populate the score matrices, compute the tracebacks.
        
        Then write everything to the output file!
        """

        self.align_params.load_params_from_file(self.input_file)

        self.populate_score_matrices()

        alignments = []
        traceback_paths = self.traceback()
        for path in traceback_paths:
            alignments.append(self.make_alignment_from_traceback(path))

        self.write_output(alignments=list(set(alignments)))

    def populate_score_matrices(self) -> None:
        """
        Method to populate the score matrices based on the data in align_params.
        Should call update(i,j) for each entry in the score matrices
        Note: You MUST initialize M, Ix, Iy in this function rather than elsewhere
        """

        N_row = len(self.align_params.seq_a) + 1
        M_col = len(self.align_params.seq_b) + 1

        self.m_matrix = ScoreMatrix('M', N_row, M_col)
        self.ix_matrix = ScoreMatrix('Ix', N_row, M_col)
        self.iy_matrix = ScoreMatrix('Iy', N_row, M_col)

        for i in range(0, N_row):
            for j in range(0, M_col):
                self.update(i,j)

        # A matrix name lookup, used in helper function _check_stop().
        self.matrices = {m.name: m for m in (self.m_matrix, self.ix_matrix, self.iy_matrix)}

        return 

    def update(self, row, col) -> None:
        """
        Method to update the matrices at a given row and column index.

        Input:
           row = the row index to update
           col = the column index to update
        """
        self.update_m(row, col)
        self.update_ix(row, col)
        self.update_iy(row, col)

        return

    def _fill_cell(self, target_matrix, row, col, candidates) -> None:
        """
        Helper function for the update functions. I used Claude to help
        me figure out how to best define/write this function.

        Pick the best of several candidate scores for a cell, record all
        tied predecessors as pointers and store the maximal score.

        Inputs:
            target_matrix = the matrix whose cell we would like to fill
            row = the row index which is being filled
            col = the column index which is being filled
            candidates = a list of candidate scores for the cell. Entries in 
            <candidates> are tuples of the form (score, matrix, prev_row, prev_col).
            This indicates the score, which matrix it came from, and where in that
            matrix it came from.
        """

        best_score = max(score for score, _, _, _ in candidates)

        pointers = {
            (matrix.name, prev_row, prev_col)
            for score, matrix, prev_row, prev_col in candidates
            if fuzzy_equals(score, best_score)
        }

        if not self.align_params.global_alignment:
            best_score = max(best_score, 0)

        target_matrix.set_pointers(row, col, pointers=pointers)
        target_matrix.set_score(row, col, best_score)

        return

    def update_m(self, row, col) -> None:
        """
        Update the score matrix M in position (row, col).
        """
        
        # Boundary conditions.
        if row == 0 and col == 0:
            self.m_matrix.set_score(row, col, 0) # No penalty for end-gaps.
            return
        elif row == 0 or col == 0:
            # This case is impossible. Set it to 0 for local, -inf for global.
            edge = 0 if not self.align_params.global_alignment else float('-inf')
            self.m_matrix.set_score(row, col, edge)
            return

        score = self.align_params.match_matrix.get_score(
            self.align_params.seq_a[row-1], self.align_params.seq_b[col-1]
        )

        self._fill_cell(self.m_matrix, row, col, [
            (self.m_matrix.get_score(row-1, col-1) + score, self.m_matrix, row - 1, col - 1),
            (self.iy_matrix.get_score(row-1, col-1) + score, self.iy_matrix, row - 1, col - 1),
            (self.ix_matrix.get_score(row-1, col-1) + score, self.ix_matrix, row - 1, col - 1)
        ])

        return

    def update_ix(self, row, col) -> None:
        """
        Update the matrix Ix in position (row, col).
        """

        # Boundary conditions.
        if row == 0: # First character is a gap in sequence A.
           # This case is impossible. Set to 0 for local alignment, -inf for global.
            edge = 0 if not self.align_params.global_alignment else float('-inf')
            self.ix_matrix.set_score(row, col, edge) 
            return
        elif col == 0 and row > 0:
            self.ix_matrix.set_score(row, col, 0) # No penalty for end-gaps.
            return

        params = self.align_params
        self._fill_cell(self.ix_matrix, row, col, [
            (self.m_matrix.get_score(row - 1, col) - params.dy, self.m_matrix, row - 1, col),
            (self.ix_matrix.get_score(row - 1, col) - params.ey, self.ix_matrix, row - 1, col)
        ])
        
        return

    def update_iy(self, row, col) -> None:
        """
        Update the matrix Iy in position (row, col). 
        """

        # Boundary conditions.
        if col == 0: # First character is a gap in sequence B.
            # This case is impossible. Set to 0 for local alignment, -inf for global.
            edge = 0 if not self.align_params.global_alignment else float('-inf')
            self.iy_matrix.set_score(row, col, edge) 
            return
        elif row == 0 and col > 0:
            self.iy_matrix.set_score(row, col, 0) # No penalty for end-gaps.
            return

        params = self.align_params
        self._fill_cell(self.iy_matrix, row, col, [
            (self.m_matrix.get_score(row, col - 1) - params.dx, self.m_matrix, row, col - 1),
            (self.iy_matrix.get_score(row, col - 1) - params.ex, self.iy_matrix, row, col - 1)
        ])
        
        return

    def find_traceback_start(self):
        """
        Finds the location to start the traceback.

        Output:
            (max_val, max_loc) where max_val is the best score
            max_loc is a set() containing tuples with the (i,j) location(s) to start the traceback
             (ex. [(1,2), (3,4)])
        """

        # For local alignment, take max over entire matrix M.
        if self.align_params.global_alignment == False:
            max_val = 0
            max_location = set() # There may be multiple locations with the maximum score.
            for i in range(self.m_matrix.nrow):
                for j in range(self.m_matrix.ncol):
                    score = self.m_matrix.get_score(i, j)
                    if score > max_val and not fuzzy_equals(score, max_val):
                        max_val = score
                        max_location = set()
                        max_location.add((i, j))
                    elif fuzzy_equals(score, max_val):
                        max_location.add((i, j))
            return (max_val, max_location)

        # For global alignment, take max over last row and last column of matrix M (ends-free alignment).
        else:
            last_row = self.m_matrix.nrow - 1
            last_col = self.m_matrix.ncol - 1
            max_val = float('-inf')
            max_location = set()
            for i in range(self.m_matrix.nrow): # Search the last column.
                score = self.m_matrix.get_score(i, last_col)
                if score > max_val and not fuzzy_equals(score, max_val):
                    max_val = score
                    max_location = set([(i, last_col)])
                elif fuzzy_equals(score, max_val):
                    max_location.add((i, last_col))

            for j in range(self.m_matrix.ncol): # Search the last row.
                score = self.m_matrix.get_score(last_row, j)
                if score > max_val and not fuzzy_equals(score, max_val):
                    max_val = score
                    max_location = set([(last_row, j)])
                elif fuzzy_equals(score, max_val):
                    max_location.add((last_row, j))

            return (max_val, max_location)

    def _check_stop(self, matrix_name: str, row, col) -> bool:
        """
        A helper function to check whether we should stop the traceback.
        The inputs specify that we are at (row, col) of matrix_name in the
        current traceback.

        Inputs:
            matrix_name = the name of the matrix
            row, col = the row and column indices
        
        Output:
        True if we should stop the traceback at (row, col), otherwise return False.
        """

        if self.align_params.global_alignment:
            return row == 0 or col == 0 # if we do global alignment, stop when only gaps remain.
        else:
            return fuzzy_equals(self.matrices[matrix_name].get_score(row, col), 0) # if local, stop when score is 0.

    def traceback(self) -> list:
        """
        Performs a traceback.
        Hint: include a way to print the traceback path. This will be helpful for debugging!
           ex. M(5,4)->Iy(4,3)->M(4,2)->Ix(3,1)->Ix(2,1)->M(1,1)->M(0,0)

        Output:
        A list containing the pointers which specify the traceback.
        """

        finished_tracebacks = []
        partial_tracebacks = []

        # Iterate through all different starting points.
        for start_point in self.find_traceback_start()[1]:
            partial_tracebacks.append([('M', start_point[0], start_point[1])])
            while partial_tracebacks:
                path = partial_tracebacks.pop()
                name, row, col = path[-1]

                if self._check_stop(name, row, col):
                    finished_tracebacks.append(path[:-1]) # Delete the stopping cell (it points to an end gap)
                else:
                    for pointer in self.matrices[name].get_pointers(row, col):
                        partial_tracebacks.append(path + [pointer])

        return finished_tracebacks

    def make_alignment_from_traceback(self, traceback_path: list) -> tuple:
        """
        Return the alignment corresponding to a given traceback.

        Inputs:
            traceback_path = a list of pointers specifying the path of the traceback.

        Output:
            A tuple containing two strings. The first being the altered version of sequence A,
            the second being the altered version of sequence B.
        """

        sequence_a = self.align_params.seq_a
        sequence_b = self.align_params.seq_b

        aligned_a = ""
        aligned_b = ""

        for pointer in traceback_path:
            matrix_name = pointer[0]
            i = pointer[1] - 1
            j = pointer[2] - 1

            # Add a match
            if matrix_name == 'M':
                aligned_a += sequence_a[i]
                aligned_b += sequence_b[j]

            # Add a gap in B
            elif matrix_name == 'Ix':
                aligned_a += sequence_a[i]
                aligned_b += '_'

            # Add a gap in A
            elif matrix_name == 'Iy':
                aligned_a += '_'
                aligned_b += sequence_b[j]

        return (aligned_a[::-1], aligned_b[::-1])

    def write_output(self, alignments: list) -> None:
        """
        Write the final score and all alignments to the output file. Follow
        the format specified in the instructions.
        
        Input:
            alignments = a list of all the alignments found.
        """

        score = self.find_traceback_start()[0]

        final_str = f'{score:.1f}\n\n'

        for alignment in alignments:
            final_str += f'{alignment[0]}\n{alignment[1]}\n\n'

        with open(self.output_file, 'w') as output_file:
            output_file.write(final_str)

        import os
        print(f"Wrote output to {os.path.abspath(self.output_file)}")

def main():

    # check that the file is being properly used
    if (len(sys.argv) !=3):
        print("Please specify an input file and an output file as args.")
        return
        
    # input variables
    input_file = sys.argv[1]
    output_file = sys.argv[2]

    # create an align object and run
    align = Align(input_file, output_file)
    align.align()


if __name__=="__main__":
    main()

