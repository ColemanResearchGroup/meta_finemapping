awk '
        {
         	A[++c] = $1
        }
        END {
                for ( i = 1; i <= c; i++ )
                {
                 	for ( j = i+1; j <= c; j++ )
                        {
                         	print A[i], A[j]
                        }
		}
        }
' $1 > $2
