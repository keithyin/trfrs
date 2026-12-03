        } else if self.match_probability_percent == 90 {
            self.num_tuple_sizes = 4;
            self.tuple_sizes[0] = 0;
            self.tuple_sizes[1] = 4;
            self.tuple_sizes[2] = 5;
            self.tuple_sizes[3] = 7;
            self.tuple_sizes[4] = 9;
            self.write_to_alignment_file("\ntuple sizes 0,4,5,7,9");
            self.tuple_max_distances[0] = 0;
            self.tuple_max_distances[1] = 29;
            self.tuple_max_distances[2] = 43;
            self.tuple_max_distances[3] = 159;
            self.tuple_max_distances[4] = self.max_distance;
            let text = format!("\ntuple distances 0, 29, 43, 159, {}", self.max_distance);
            self.write_to_alignment_file(&text);
            waitdata = &WAITDATA90;
            sumdata = &SUMDATA90;

        } else if self.match_probability_percent == 95 {
            self.num_tuple_sizes = 4;
            self.tuple_sizes[0] = 0;
            self.tuple_sizes[1] = 4;
            self.tuple_sizes[2] = 6;
            self.tuple_sizes[3] = 8;
            self.tuple_sizes[4] = 10;
            self.write_to_alignment_file("\ntuple sizes 0,4,6,8,10");
            self.tuple_max_distances[0] = 0;
            self.tuple_max_distances[1] = 29;
            self.tuple_max_distances[2] = 43;
            self.tuple_max_distances[3] = 159;
            self.tuple_max_distances[4] = self.max_distance;
            let text = format!("\ntuple distances 0, 29, 43, 159, {}", self.max_distance);
            self.write_to_alignment_file(&text);
            waitdata = &WAITDATA95;
            sumdata = &SUMDATA95;

        } else if self.match_probability_percent == 99 {
            self.num_tuple_sizes = 4;
            self.tuple_sizes[0] = 0;
            self.tuple_sizes[1] = 4;
            self.tuple_sizes[2] = 7;
            self.tuple_sizes[3] = 9;
            self.tuple_sizes[4] = 10;
            self.write_to_alignment_file("\ntuple sizes 0,4,7,9,10");
            self.tuple_max_distances[0] = 0;
            self.tuple_max_distances[1] = 29;
            self.tuple_max_distances[2] = 43;
            self.tuple_max_distances[3] = 159;
            self.tuple_max_distances[4] = self.max_distance;
            let text = format!("\ntuple distances 0, 29, 43, 159, {}", self.max_distance);
            self.write_to_alignment_file(&text);
            waitdata = &WAITDATA99;
            sumdata = &SUMDATA99;

        } else if self.match_probability_percent == 100 {
            self.num_tuple_sizes = 3;
            self.tuple_sizes[0] = 0;
            self.tuple_sizes[1] = 4;
            self.tuple_sizes[2] = 8;
            self.tuple_sizes[3] = 10;
            self.write_to_alignment_file("\ntuple sizes 0,4,8,10");
            self.tuple_max_distances[0] = 0;
            self.tuple_max_distances[1] = 29;
            self.tuple_max_distances[2] = 43;
            self.tuple_max_distances[3] = self.max_distance;
            let text = format!("\ntuple distances 0, 29, 43, {}", self.max_distance);
            self.write_to_alignment_file(&text);
            waitdata = &WAITDATA100;
            sumdata = &SUMDATA100;
